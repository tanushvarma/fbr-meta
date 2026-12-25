"""Run manifest: the exact set of files one pipeline run wrote, with their checksums.

``run_all.py`` starts a fresh ``results_v3/run_manifest.json`` tied to the run's ``run_id`` (also in
``run_info.json``). Every producer (``run_all``, ``collect_numbers``, ``make_figures``, ``export_supplementary``)
then records the files it wrote: each one notes the time it started and, when it finishes, records every file
under its output directory modified since then. Files left over from earlier runs are older, so they are never
recorded, and ``export_release.py`` can archive exactly this run's outputs and list the rest as stale.

Entries are ``{"root": "results" | "supplementary", "path": <posix path relative to that root>, "sha256",
"producer"}``; a producer that rewrites a file replaces its entry."""

from __future__ import annotations

import hashlib
import json
import logging
import time
from collections.abc import Collection
from pathlib import Path

logger = logging.getLogger(__name__)

MANIFEST = "run_manifest.json"
ROOTS = ("results", "supplementary")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def start_time() -> int:
    """Producer start, floored to the whole second so filesystems with coarse mtimes still see later writes."""
    now = time.time_ns()
    return now - now % 1_000_000_000


def start_manifest(results: Path, run_id: str) -> None:
    """A new, empty manifest for run ``run_id`` (replaces any manifest of an earlier run)."""
    write_manifest(results, {"run_id": run_id, "files": []})


def load_manifest(results: Path) -> dict:
    return json.loads((results / MANIFEST).read_text())


def write_manifest(results: Path, manifest: dict) -> None:
    manifest["files"].sort(key=lambda e: (e["root"], e["path"]))
    (results / MANIFEST).write_text(json.dumps(manifest, indent=2) + "\n")


def written_since(directory: Path, since_ns: int) -> list[Path]:
    return sorted(
        p for p in directory.rglob("*") if p.is_file() and p.name != MANIFEST and p.stat().st_mtime_ns >= since_ns
    )


def record_outputs(
    results: Path, directory: Path, root: str, producer: str, since_ns: int, only: Collection[Path] | None = None
) -> int:
    """Record every file under ``directory`` written since ``since_ns`` as an output of ``producer``.

    ``only`` (paths under ``directory``) restricts the claim to that allowlist, so a producer sharing a directory
    with another one cannot re-claim files the other wrote within the same (floored) second.

    Requires the manifest of the run described by ``results/run_info.json``; without one (results from before
    manifests existed) it only warns, and ``export_release.py`` will refuse those results. Returns the count."""
    if root not in ROOTS:
        raise ValueError(f"root must be one of {ROOTS}, got {root!r}")
    info_path, manifest_path = results / "run_info.json", results / MANIFEST
    if not manifest_path.is_file() or not info_path.is_file():
        logger.warning("No %s in %s: outputs of %s are not recorded (rerun run_all.py)", MANIFEST, results, producer)
        return 0
    manifest = load_manifest(results)
    run_id = json.loads(info_path.read_text()).get("run_id")
    if manifest.get("run_id") != run_id:
        raise RuntimeError(f"{manifest_path} belongs to run {manifest.get('run_id')}, run_info.json to {run_id}")
    files = written_since(directory, since_ns)
    if only is not None:
        allowed = {Path(p).resolve() for p in only}
        files = [p for p in files if p.resolve() in allowed]
    new = {(root, p.relative_to(directory).as_posix()) for p in files}
    kept = [e for e in manifest["files"] if (e["root"], e["path"]) not in new]
    added = [
        {"root": root, "path": p.relative_to(directory).as_posix(), "sha256": sha256_file(p), "producer": producer}
        for p in files
    ]
    manifest["files"] = kept + added
    write_manifest(results, manifest)
    return len(added)
