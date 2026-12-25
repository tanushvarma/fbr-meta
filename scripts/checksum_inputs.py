#!/usr/bin/env python3
"""Write or verify ``data/SHA256SUMS``: the expected SHA-256 of every GEO, MSigDB and HCOP input file.

The manifest uses ``sha256sum`` format with paths relative to the repository root, so
``sha256sum -c data/SHA256SUMS`` (or ``shasum -a 256 -c``) verifies a fresh download as well as ``--check``.

    python scripts/checksum_inputs.py                      # hash the local inputs and write the manifest
    python scripts/checksum_inputs.py --from-run-info results_v3/run_info.json   # take hashes from a run record
    python scripts/checksum_inputs.py --check              # verify local inputs against the manifest

The input list is the one ``run_all.py`` records in ``run_info.json`` (``input_files``), so the two never diverge,
plus the Provenance Audit's ``provenance_input_files`` (``run_provenance.py`` verifies them against this manifest at
startup and records their hashes in ``results_v3/provenance/provenance_summary.json``)."""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from fbr_meta.config import DEFAULT_CONFIG, load_config  # noqa: E402


def _script(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load scripts/{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _run_all():
    return _script("run_all")


def input_paths(cfg: dict, data_dir: Path, gse_dir: Path) -> dict[str, Path]:
    """Input key -> path of every input: run_all's (as recorded in run_info) plus the provenance inputs."""
    gmt, hcop = Path(cfg["gene_sets"]["hallmark"]), Path(cfg["gene_sets"]["hcop_mouse"])
    paths = _run_all().input_files(cfg, gse_dir, data_dir, gmt, hcop)
    return paths | _script("run_provenance").provenance_input_files(cfg, data_dir, gse_dir)


def key_to_path(key: str, cfg: dict, data_dir: Path, gse_dir: Path) -> Path:
    """Inverse of the run_info key scheme, for manifests built from a run record without the files present."""
    if key == "hallmark_gmt":
        return Path(cfg["gene_sets"]["hallmark"])
    if key == "hcop_mouse":
        return Path(cfg["gene_sets"]["hcop_mouse"])
    study, name = key.split("/", 1)
    if study == "provenance":
        return data_dir / key
    return gse_dir / name if study == "GSE175889" else data_dir / name


def manifest_text(hashes: dict[Path, str]) -> str:
    return "".join(f"{digest}  {path.as_posix()}\n" for path, digest in sorted(hashes.items()))


def parse_manifest(text: str) -> dict[Path, str]:
    out = {}
    for line in text.splitlines():
        if line.strip() and not line.startswith("#"):
            digest, path = line.split("  ", 1)
            out[Path(path)] = digest
    return out


def merge(existing: dict[Path, str], new: dict[Path, str], what: str) -> dict[Path, str]:
    """``existing`` plus ``new``; a path pinned to a different hash refuses (a pin is never silently overwritten)."""
    conflicts = sorted(str(p) for p, d in new.items() if p in existing and existing[p] != d)
    if conflicts:
        raise SystemExit(
            f"{what}: {len(conflicts)} input(s) conflict with their pinned hash (resolve by hand, never "
            "overwrite):\n  " + "\n  ".join(conflicts)
        )
    return existing | new


def check(manifest: Path, sha256_file) -> list[str]:
    """Problems found (missing or mismatched files); empty means every input verifies."""
    problems = []
    for path, digest in parse_manifest(manifest.read_text()).items():
        if not path.is_file():
            problems.append(f"missing: {path}")
        elif sha256_file(path) != digest:
            problems.append(f"checksum mismatch: {path}")
    return problems


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    ap.add_argument("--data", type=Path, default=Path("data"))
    ap.add_argument("--gse175889", type=Path, default=Path("data/GSE175889_RAW"))
    ap.add_argument("--manifest", type=Path, default=Path("data/SHA256SUMS"))
    ap.add_argument("--from-run-info", type=Path, default=None, help="Take hashes from a run_info.json")
    ap.add_argument("--check", action="store_true", help="Verify local inputs against the manifest")
    args = ap.parse_args()

    sha256_file = _run_all().sha256_file
    if args.check:
        problems = check(args.manifest, sha256_file)
        if problems:
            raise SystemExit(f"{len(problems)} input(s) fail verification:\n  " + "\n  ".join(problems))
        print(f"All inputs in {args.manifest} verify")
        return

    cfg = load_config(args.config)
    if args.from_run_info is not None:
        recorded = json.loads(args.from_run_info.read_text())["input_sha256"]
        missing = sorted(k for k, v in recorded.items() if not v)
        if missing:
            raise SystemExit(f"{args.from_run_info} has no hash for: {', '.join(missing)}")
        prov = args.from_run_info.parent / "provenance" / "provenance_summary.json"
        if not prov.is_file():
            raise SystemExit(f"{prov} not found: run run_provenance.py so its input hashes are recorded")
        prov_hashes = json.loads(prov.read_text())["input_sha256"]
        clash = sorted(k for k in prov_hashes.keys() & recorded.keys() if prov_hashes[k] != recorded[k])
        if clash:
            raise SystemExit(f"{prov} and {args.from_run_info} record different hashes for: {', '.join(clash)}")
        recorded |= prov_hashes
        missing = sorted(k for k, v in recorded.items() if not v)
        if missing:
            raise SystemExit(f"{prov} has no hash for: {', '.join(missing)}")
        hashes = {key_to_path(k, cfg, args.data, args.gse175889): v for k, v in recorded.items()}
    else:
        paths = input_paths(cfg, args.data, args.gse175889)
        absent = sorted(str(p) for p in paths.values() if not p.is_file())
        if absent:
            raise SystemExit("Inputs not found (download them first, see README):\n  " + "\n  ".join(absent))
        hashes = {p: sha256_file(p) for p in paths.values()}
    if args.manifest.is_file():
        hashes = merge(parse_manifest(args.manifest.read_text()), hashes, str(args.manifest))
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    args.manifest.write_text(manifest_text(hashes))
    print(f"Wrote {len(hashes)} checksums to {args.manifest}")


if __name__ == "__main__":
    main()
