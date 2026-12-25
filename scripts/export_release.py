#!/usr/bin/env python3
"""Build the archival release bundle (for the Zenodo deposit) from a completed, clean pipeline run.

The bundle ``release/fbr-meta-<label>/`` holds exactly the files listed in ``results_v3/run_manifest.json``, the
record of what this run's producers (run_all, collect_numbers, make_figures, export_supplementary) wrote:

- ``results_v3/``: the run's CSVs (gzipped, except the plain-text ledger), ``run_info.json``, figures and
  ``run_manifest.json``, in the same layout as ``results_v3/``;
- ``supplementary_tables/``: the exported tables and their README;
- ``config.yaml``: the configuration the run used;
- ``release_info.json``: run commit, release commit, run id, and the stale files that were left out;
- ``SHA256SUMS``: a ``sha256sum -c`` manifest of every other file.

The build refuses unless:

- the run completed on a clean tree with this ``config.yaml``;
- every manifest file is present with its recorded checksum, and every required output (``REQUIRED``) is among them;
- Table S5 is the current ledger;
- the run's commit is HEAD, or an ancestor of HEAD whose later commits touch only this run's output files;
- nothing outside this run's output files is uncommitted.

Files in the output directories that the run did not write (left over from earlier runs or retired analyses) are
listed and not archived. Run the release rerun into an empty ``results_v3`` so there are none."""

from __future__ import annotations

import argparse
import gzip
import json
import logging
import re
import shutil
import subprocess
import sys
from collections.abc import Callable
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from fbr_meta.run_manifest import MANIFEST as RUN_MANIFEST  # noqa: E402
from fbr_meta.run_manifest import load_manifest, sha256_file  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

LEDGER = "numbers_for_manuscript.csv"
SUPP_LEDGER = "Table_S5_numbers_for_manuscript.csv"
MANIFEST = "SHA256SUMS"
BUNDLE_DIRS = {"results": "results_v3", "supplementary": "supplementary_tables"}
LABEL_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")

# Outputs every release must contain; the build fails if this run's manifest lacks any of them.
REQUIRED = {
    "results": (
        "run_info.json",
        LEDGER,
        "DE_all_genes_all_datasets.csv",
        "DE_fibroblast_6wk_all_genes.csv",
        "pathway_enrichment_hallmark.csv",
        "meta/meta_severity_axis.csv",
        "meta/meta_all_contrasts_long.csv",
        "figures/figure1_material_programs.png",
        "figures/figure2_severity_axis.png",
        "figures/figure3_fibroblast_persistence.png",
        "robustness/macrophage_severity_gene_support.csv",
        "robustness/severity_gene_support_GSE227908_4wk.csv",
        "robustness/pseudobulk_macrophage_GSE175889.csv",
        "robustness/cross_study_pair_stats.csv",
        "robustness/label_scenario_summary.csv",
        "robustness/contaminant_source_tipping.csv",
        "provenance/gse138027_identity.csv",
        "provenance/age_audit.csv",
        "provenance/naive_anchor_audit.csv",
        "provenance/naive_injection_audit.csv",
        "provenance/cd45_young_old_permutation_audit.csv",
        "provenance/scenario_annotations.csv",
        "provenance/provenance_summary.csv",
        "provenance/provenance_summary.json",
    ),
    "supplementary": (
        "README.md",
        "Table_S1_macrophage_severity_gene_support.csv",
        "Table_S2_severity_gene_support_GSE227908_4wk.csv",
        "Table_S3_implant_vs_saline_macrophage.csv",
        "Table_S4_pathway_enrichment_hallmark.csv",
        SUPP_LEDGER,
        "Table_S8_provenance_audit.csv",
    ),
}


PROVENANCE_SUMMARY_JSON = "provenance/provenance_summary.json"
PROVENANCE_SUMMARY_CSV = "provenance/provenance_summary.csv"
S8 = "Table_S8_provenance_audit.csv"


class ReleaseError(SystemExit):
    """A precondition of the release build failed."""


# ---------------------------------------------------------------- git


def git(*cmd: str, repo: Path = ROOT, strip: bool = True) -> str:
    out = subprocess.run(["git", "-C", str(repo), *cmd], capture_output=True, text=True, check=True).stdout
    return out.strip() if strip else out


def parse_porcelain_z(out: str) -> list[str]:
    """Every path in ``git status --porcelain=v1 -z`` output, both sides of renames and copies."""
    tokens, paths, i = out.split("\0"), [], 0
    while i < len(tokens):
        entry = tokens[i]
        i += 1
        if not entry:
            continue
        xy, path = entry[:2], entry[3:]
        paths.append(path)
        if "R" in xy or "C" in xy:  # -z: the source path follows as its own token
            paths.append(tokens[i])
            i += 1
    return paths


def status_paths(repo: Path = ROOT) -> list[str]:
    return parse_porcelain_z(git("status", "--porcelain=v1", "-z", "--untracked-files=all", repo=repo, strip=False))


def changed_since(run_commit: str | None, repo: Path = ROOT) -> list[str] | None:
    """Paths changed between ``run_commit`` and HEAD, or None when it is not an ancestor of HEAD."""
    if not run_commit:
        return None
    ancestor = subprocess.run(["git", "-C", str(repo), "merge-base", "--is-ancestor", run_commit, "HEAD"])
    if ancestor.returncode != 0:
        return None
    out = git("diff", "--name-only", "--no-renames", "-z", run_commit, "HEAD", repo=repo, strip=False)
    return [p for p in out.split("\0") if p]


# ---------------------------------------------------------------- checks


def check_outputs(results: Path, supp: Path, info: dict) -> tuple[list[dict], list[str], list[str]]:
    """(manifest entries, stale files, problems) for this run's outputs."""
    roots = {"results": results, "supplementary": supp}
    if not (results / RUN_MANIFEST).is_file():
        msg = f"{results / RUN_MANIFEST} not found: these results predate run manifests; rerun scripts/run_all.py"
        return [], [], [msg]
    manifest = load_manifest(results)
    problems = []
    if manifest.get("run_id") != info.get("run_id"):
        problems.append(f"{RUN_MANIFEST} run_id {manifest.get('run_id')} != run_info run_id {info.get('run_id')}")
    entries = manifest["files"]
    for e in entries:
        path = roots[e["root"]] / e["path"]
        if not path.is_file():
            problems.append(f"missing: {e['root']}/{e['path']}")
        elif sha256_file(path) != e["sha256"]:
            problems.append(f"changed since {e['producer']} wrote it: {e['root']}/{e['path']}")
    listed = {(e["root"], e["path"]) for e in entries}
    for root, paths in REQUIRED.items():
        for rel in paths:
            if (root, rel) not in listed:
                problems.append(f"required output not written by this run: {root}/{rel}")
    ledger, supp_ledger = results / LEDGER, supp / SUPP_LEDGER
    if ledger.is_file() and supp_ledger.is_file() and supp_ledger.read_bytes() != ledger.read_bytes():
        problems.append(f"{supp_ledger} is not the current ledger: run scripts/export_supplementary.py")
    problems += check_provenance_audit(results, supp, info)
    stale = [
        f"{root}/{p.relative_to(d).as_posix()}"
        for root, d in roots.items()
        if d.is_dir()
        for p in sorted(d.rglob("*"))
        if p.is_file() and p.name != RUN_MANIFEST and (root, p.relative_to(d).as_posix()) not in listed
    ]
    return entries, stale, problems


def check_provenance_audit(results: Path, supp: Path, info: dict) -> list[str]:
    """The Provenance Audit may enter a release only when its inputs were pinned, it annotates this run (run_id and
    config hash), and S8 holds exactly the current ``provenance_summary.csv`` (a stale S8 refuses)."""
    problems = []
    summary_path = results / PROVENANCE_SUMMARY_JSON
    if summary_path.is_file():
        summary = json.loads(summary_path.read_text())
        if summary.get("inputs_pinned") is not True:
            problems.append("the Provenance Audit ran with unpinned inputs (--allow-unpinned): rerun it pinned")
        if summary.get("run_id") != info.get("run_id"):
            problems.append(f"{PROVENANCE_SUMMARY_JSON} annotates another run_all run than run_info.json")
        if summary.get("config_sha256") != info.get("config_sha256"):
            problems.append(f"{PROVENANCE_SUMMARY_JSON} was computed under a different config than the run")
    summary_csv, s8 = results / PROVENANCE_SUMMARY_CSV, supp / S8
    if summary_csv.is_file() and s8.is_file() and _cells(s8) != _cells(summary_csv):
        problems.append(f"{s8} is not the current {PROVENANCE_SUMMARY_CSV}: run scripts/export_supplementary.py")
    return problems


def _cells(path: Path) -> list[list[str]]:
    """A CSV's cells as exact text (S8 is written by a text round trip, so compare cells, not quoting)."""
    import csv

    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.reader(fh))


def generated_repo_paths(entries: list[dict], results: Path, supp: Path, repo: Path = ROOT) -> set[str]:
    """Repository-relative paths of this run's output files (exact files, never whole directories)."""
    roots = {"results": results, "supplementary": supp}
    out = set()
    run_level = [{"root": "results", "path": "run_info.json"}, {"root": "results", "path": RUN_MANIFEST}]
    for e in [*entries, *run_level]:
        try:
            out.add((roots[e["root"]] / e["path"]).resolve().relative_to(repo.resolve()).as_posix())
        except ValueError:
            pass  # output directory outside the repository: cannot be tracked, nothing to exempt
    return out


def check_provenance(
    info: dict,
    config: Path,
    head: str,
    status: list[str],
    since: Callable[[str | None], list[str] | None],
    generated: set[str],
) -> list[str]:
    problems = []
    if info.get("completed") is not True:
        problems.append("run_info.json is not marked completed (the run crashed or is still running)")
    if info.get("git_dirty") is not False:
        problems.append("the pipeline ran on a dirty or unknown working tree (rerun with --require-clean)")
    if info.get("config_sha256") != sha256_file(config):
        problems.append(f"{config} differs from the config the run used (config_sha256 mismatch)")
    run_commit = info.get("git_commit")
    if run_commit != head:
        changed = since(run_commit)
        if changed is None:
            problems.append(f"run_info git_commit {run_commit} is not HEAD {head} or an ancestor of it")
        else:
            code = sorted(set(changed) - generated)
            if code:
                problems.append(
                    f"commits since the run ({run_commit[:12]}..HEAD) change files that are not outputs of this run: "
                    + ", ".join(code[:10])
                )
    dirty = sorted(set(status) - generated)
    if dirty:
        problems.append("uncommitted changes outside this run's output files: " + ", ".join(dirty[:10]))
    return problems


def check_release(
    results: Path,
    config: Path,
    supp: Path,
    head: str,
    status: list[str],
    since: Callable[[str | None], list[str] | None],
    repo: Path = ROOT,
) -> tuple[dict, list[dict], list[str]]:
    """Every precondition of a release build; returns (run_info, manifest entries, stale files)."""
    info_path = results / "run_info.json"
    if not info_path.is_file():
        raise ReleaseError(f"{info_path} not found: run scripts/run_all.py first")
    info = json.loads(info_path.read_text())
    entries, stale, problems = check_outputs(results, supp, info)
    generated = generated_repo_paths(entries, results, supp, repo)
    problems += check_provenance(info, config, head, status, since, generated)
    if problems:
        raise ReleaseError("Refusing to build the release bundle:\n  - " + "\n  - ".join(problems))
    return info, entries, stale


# ---------------------------------------------------------------- bundle


def release_name(head: str, label: str | None = None, repo: Path = ROOT) -> str:
    """``fbr-meta-<label>``; default label: the tag on HEAD, else the short commit. Must be one safe path segment."""
    if label is None:
        try:
            label = git("describe", "--tags", "--exact-match", "HEAD", repo=repo)
        except subprocess.CalledProcessError:
            label = head[:12]
    if not LABEL_RE.fullmatch(label) or ".." in label:
        raise ReleaseError(f"release label {label!r} must match {LABEL_RE.pattern} and not contain '..'")
    return f"fbr-meta-{label}"


def bundle_path(entry: dict) -> str:
    rel = f"{BUNDLE_DIRS[entry['root']]}/{entry['path']}"
    if entry["root"] == "results" and rel.endswith(".csv") and entry["path"] != LEDGER:
        rel += ".gz"
    return rel


def _gzip_copy(src: Path, dst: Path) -> None:
    """Deterministic gzip (no name, mtime 0), so the same table always gives the same checksum."""
    with src.open("rb") as fin, dst.open("wb") as raw, gzip.GzipFile("", "wb", 9, raw, mtime=0) as fout:
        shutil.copyfileobj(fin, fout)


def write_manifest(bundle: Path) -> Path:
    files = sorted(p for p in bundle.rglob("*") if p.is_file() and p.name != MANIFEST)
    lines = [f"{sha256_file(p)}  {p.relative_to(bundle).as_posix()}\n" for p in files]
    path = bundle / MANIFEST
    path.write_text("".join(lines))
    return path


def verify_manifest(bundle: Path) -> list[str]:
    """Paths whose checksum does not match (or that are missing / unlisted); empty means the bundle verifies."""
    listed = {}
    for line in (bundle / MANIFEST).read_text().splitlines():
        digest, rel = line.split("  ", 1)
        listed[rel] = digest
    bad = [rel for rel, d in listed.items() if not (bundle / rel).is_file() or sha256_file(bundle / rel) != d]
    present = {p.relative_to(bundle).as_posix() for p in bundle.rglob("*") if p.is_file() and p.name != MANIFEST}
    return sorted(bad + sorted(present - set(listed)))


def build_bundle(
    entries: list[dict],
    results: Path,
    supp: Path,
    config: Path,
    dest: Path,
    name: str,
    release_info: dict,
    force: bool = False,
) -> Path:
    """Copy exactly ``entries`` into ``dest/name``; returns the SHA256SUMS path."""
    bundle = (dest / name).resolve()
    if bundle.parent != dest.resolve():
        raise ReleaseError(f"bundle path {bundle} is not directly inside {dest.resolve()}")
    if bundle.exists():
        if not force:
            raise ReleaseError(f"{bundle} already exists (use --force to rebuild it)")
        shutil.rmtree(bundle)
    roots = {"results": results, "supplementary": supp}
    for e in entries:
        src, target = roots[e["root"]] / e["path"], bundle / bundle_path(e)
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.name.endswith(".csv.gz"):
            _gzip_copy(src, target)
        else:
            shutil.copy2(src, target)
    shutil.copy2(results / RUN_MANIFEST, bundle / BUNDLE_DIRS["results"] / RUN_MANIFEST)
    shutil.copy2(config, bundle / "config.yaml")
    (bundle / "release_info.json").write_text(json.dumps(release_info, indent=2) + "\n")
    return write_manifest(bundle)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, default=ROOT / "results_v3")
    ap.add_argument("--config", type=Path, default=ROOT / "config.yaml")
    ap.add_argument("--supplementary", type=Path, default=ROOT / "manuscript" / "supplementary_tables")
    ap.add_argument("--dest", type=Path, default=ROOT / "release")
    ap.add_argument("--label", default=None, help="Bundle name suffix, e.g. the release tag (default: HEAD tag/commit)")
    ap.add_argument("--force", action="store_true", help="Replace an existing bundle of the same name")
    ap.add_argument("--verify", type=Path, default=None, help="Only verify an existing bundle's SHA256SUMS")
    args = ap.parse_args()

    if args.verify is not None:
        bad = verify_manifest(args.verify)
        if bad:
            raise ReleaseError(f"{len(bad)} file(s) fail verification: " + ", ".join(bad))
        logger.info("%s verifies", args.verify)
        return

    head = git("rev-parse", "HEAD")
    name = release_name(head, args.label)
    info, entries, stale = check_release(
        args.results, args.config, args.supplementary, head, status_paths(), changed_since
    )
    for path in stale:
        logger.warning("not written by this run, not archived: %s", path)
    release_info = {
        "label": name.removeprefix("fbr-meta-"),
        "run_id": info["run_id"],
        "run_commit": info["git_commit"],
        "release_commit": head,
        "built_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "stale_not_archived": stale,
    }
    args.dest.mkdir(parents=True, exist_ok=True)
    manifest = build_bundle(
        entries, args.results, args.supplementary, args.config, args.dest, name, release_info, force=args.force
    )
    n_files = len(manifest.read_text().splitlines())
    logger.info("Release bundle %s: %d files (%d stale files left out)", manifest.parent, n_files, len(stale))


if __name__ == "__main__":
    main()
