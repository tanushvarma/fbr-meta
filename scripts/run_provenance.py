#!/usr/bin/env python3
"""Provenance Audit of the GSE175889 deposit (ADR-0012). Runs after ``run_all.py`` and before ``collect_numbers.py``.

Writes ``results_v3/provenance/``: the GSE138027 Cross-Deposit Identity table, the CD45 age audit, the Naive Anchor
Audit (CD45 sets primary, fibroblast sets diagnostic), the P(4,3) injection and 4! permutation audits, the scenario
annotations and a summary (Supplementary Table S8). Results annotate the Label Scenarios; they never select one.

Inputs are the ``provenance_input_files`` (verified against ``data/SHA256SUMS`` at startup) plus the GSE175889
library CSVs ``run_all.py`` already reads. The heavy parses (count deposits, QC, annotation, pseudobulk) are cached
under ``cache/provenance/<key>``, key = SHA-256 of the input checksums, the provenance / QC / marker config and
``CACHE_SCHEMA_VERSION``; ``--no-cache`` recomputes."""

from __future__ import annotations

# Before anything imports numba (scanpy, via fbr_meta.provenance.gate_cells): a fresh Numba cache (ADR-0013).
if __name__ == "__main__":
    from fbr_meta.numba_cache import use_private_numba_cache

    use_private_numba_cache()

import argparse
import gzip
import hashlib
import importlib.util
import json
import logging
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from fbr_meta.config import DEFAULT_CONFIG, SCENARIO_INDEPENDENT, label_scenarios, load_config
from fbr_meta.provenance import (
    Library,
    age_audit,
    available,
    core_barcodes,
    gate_cells,
    identity_outcome,
    injection_audit,
    integer_counts,
    match_matrices,
    naive_anchor_audit,
    parse_soft,
    permutation_audit,
    rank1_mappings,
    rank_text,
    split_by_library,
    table5_totals,
    tables_age_relation,
    top_variable_genes,
)
from fbr_meta.run_manifest import load_manifest, record_outputs, sha256_file, start_time

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

ROOT = Path(__file__).resolve().parents[1]
CACHE_SCHEMA_VERSION = 2
OUT_DIR = "provenance"
OUTPUTS = (
    "gse138027_identity.csv",
    "age_audit.csv",
    "naive_anchor_audit.csv",
    "naive_injection_audit.csv",
    "cd45_young_old_permutation_audit.csv",
    "scenario_annotations.csv",
    "provenance_summary.csv",
    "provenance_summary.json",
)
CACHED = ("identity.csv", "library_cells.csv", "pseudobulk.csv")
EXISTING_AUDIT = "robustness/gse175889_label_permutation_audit.csv"


# ---------------------------------------------------------------- inputs


def single_file(directory: Path, gsm: str) -> Path:
    hits = sorted(directory.glob(f"{gsm}_*.csv.gz"))
    if len(hits) != 1:
        raise FileNotFoundError(f"Expected exactly 1 file for {gsm} in {directory}, found {len(hits)}")
    return hits[0]


def provenance_input_files(cfg: dict, data_dir: Path, gse_dir: Path) -> dict[str, Path]:
    """Key -> path of every input only the Provenance Audit reads (run_all's ``input_files`` stays untouched).
    Keys: ``provenance/...`` for files under ``data/provenance`` (path = data_dir / key) and ``GSE175889/<file>``
    for the naive library CSVs (path = gse_dir / file), the same scheme as run_info."""
    p = cfg["provenance"]
    rels = [p["gse138027"]["counts"], p["gse138027"]["metas"], p["soft"], p["cherry_table2"], p["cherry_table5"]]
    inputs: dict[str, Path] = {}
    for rel in rels:
        if not str(rel).startswith("provenance/"):
            raise ValueError(f"provenance input {rel!r} must live under data/provenance/")
        inputs[str(rel)] = data_dir / rel
    for gsm in p["naive"].values():
        hit = single_file(gse_dir, gsm)
        inputs[f"GSE175889/{hit.name}"] = hit
    return inputs


def dataset_files(cfg: dict, gse_dir: Path) -> dict[str, Path]:
    """The GSE175889 library CSVs the audit re-reads (also run_all inputs)."""
    g = cfg["gse175889"]
    sets = [s["samples"] for s in g["datasets"].values()] + [g["fibroblast_6wk"]["samples"]]
    out = {}
    for samples in sets:
        for gsm in samples.values():
            hit = single_file(gse_dir, gsm)
            out[f"GSE175889/{hit.name}"] = hit
    return out


def verify_pinned(inputs: dict[str, Path], checksums: Path, hashes: dict[str, str]) -> None:
    """Every provenance input must be listed in ``checksums`` with the file's current hash."""
    if not checksums.is_file():
        raise SystemExit(f"{checksums} not found: pin the inputs with scripts/checksum_inputs.py first")
    pinned = _load("checksum_inputs").parse_manifest(checksums.read_text())
    pinned = {p.resolve(): d for p, d in pinned.items()}
    problems = []
    for key, path in inputs.items():
        digest = pinned.get(path.resolve())
        if digest is None:
            problems.append(f"not pinned: {path}")
        elif digest != hashes[key]:
            problems.append(f"checksum mismatch: {path}")
    if problems:
        raise SystemExit(f"{checksums}: provenance inputs fail verification:\n  " + "\n  ".join(problems))


def verify_run(out: Path, config_path: Path, hashes: dict[str, str], shared: list[str]) -> dict:
    """The run_all record this audit annotates: it must be complete, must have used this exact config file (which
    holds the ``provenance`` block, incl. ``naive_expectation``), and must have read the same bytes for every
    GSE175889 library the audit re-reads. Returns the run record."""
    info_path = out / "run_info.json"
    if not info_path.is_file():
        raise SystemExit(f"No run_info.json in {out}: run run_all.py first")
    info = json.loads(info_path.read_text())
    problems = []
    if info.get("completed") is not True:
        problems.append("run_info.json is not marked completed (run_all crashed or is still running)")
    if info.get("config_sha256") != sha256_file(config_path):
        problems.append(f"{config_path} is not the config run_all used (config_sha256 mismatch)")
    recorded = info.get("input_sha256") or {}
    for key in shared:
        if key not in recorded:
            problems.append(f"{key}: not an input of the recorded run_all run")
        elif recorded[key] != hashes[key]:
            problems.append(f"{key}: differs from the bytes run_all read (sha256 mismatch)")
    if problems:
        raise SystemExit(f"{info_path}: the Provenance Audit cannot annotate this run:\n  " + "\n  ".join(problems))
    return info


def cache_key(hashes: dict[str, str], cfg: dict) -> str:
    g = cfg["gse175889"]
    parsing = {
        "provenance": cfg["provenance"],
        "qc": cfg["qc"],
        # Ordered: gate_cells breaks score ties by panel order, which sort_keys would erase.
        "markers": [[name, list(genes)] for name, genes in cfg["markers"].items()],
        "seed": cfg["seed"],
        "datasets": g["datasets"],
        "fibroblast_6wk": g["fibroblast_6wk"],
    }
    blob = json.dumps(
        {"inputs": sorted(hashes.items()), "config": parsing, "schema": CACHE_SCHEMA_VERSION},
        sort_keys=True,
        ensure_ascii=True,
    )
    return hashlib.sha256(blob.encode()).hexdigest()


# ---------------------------------------------------------------- heavy parses (cached)


def read_deposit_gse138027(cfg: dict, data_dir: Path) -> tuple[dict[str, Library], dict[str, str]]:
    """GSE138027's three libraries. The metas table must describe exactly the count matrix's cells (same
    (library, barcode) pairs, none duplicated), one condition per library, and exactly three distinct conditions."""
    spec = cfg["provenance"]["gse138027"]
    counts = pd.read_csv(data_dir / spec["counts"], index_col=0)
    metas = pd.read_csv(data_dir / spec["metas"], index_col=0)
    meta_libs = split_by_library(metas.index, spec["library_regex"])
    count_libs = split_by_library(counts.columns, spec["library_regex"])
    names = {str(k): v for k, v in spec["condition_names"].items()}

    def cells(index: pd.Index, libs: dict[str, np.ndarray], what: str) -> pd.MultiIndex:
        pairs = pd.MultiIndex.from_tuples(
            [(lib, bc) for lib, rows in libs.items() for bc in core_barcodes(index[rows], spec["barcode_regex"], what)]
        )
        if pairs.has_duplicates:
            raise ValueError(f"GSE138027 {what}: duplicated cells, e.g. {pairs[pairs.duplicated()][:3].tolist()}")
        return pairs

    in_meta, in_counts = cells(metas.index, meta_libs, "metas"), cells(counts.columns, count_libs, "counts")
    missing, extra = in_counts.difference(in_meta), in_meta.difference(in_counts)
    if len(missing) or len(extra):
        raise ValueError(
            f"GSE138027 metas and counts describe different cells: {len(missing)} count cells without metadata "
            f"(e.g. {missing[:3].tolist()}), {len(extra)} metadata rows without counts (e.g. {extra[:3].tolist()})"
        )
    conditions = {}
    for lib, rows in meta_libs.items():
        vals = set(metas[spec["condition_column"]].iloc[rows].astype(str))
        if len(vals) != 1 or not vals <= set(names):
            raise ValueError(f"GSE138027 library {lib}: conditions {sorted(vals)} (expected one of {sorted(names)})")
        conditions[f"GSE138027:{lib}"] = names[vals.pop()]
    if len(set(conditions.values())) != 3 or len(conditions) != 3:
        raise ValueError(f"GSE138027: expected 3 libraries with 3 distinct conditions, got {conditions}")
    x = counts.to_numpy()
    libs = {}
    for lib, cols in count_libs.items():
        name = f"GSE138027:{lib}"
        bcs = core_barcodes(counts.columns[cols], spec["barcode_regex"], name)
        libs[name] = Library(name, bcs, pd.Index(counts.index.astype(str)), integer_counts(x[:, cols].T, name))
    return libs, conditions


def read_deposit_gse175889(cfg: dict, gse_dir: Path) -> tuple[dict[str, Library], dict[str, str]]:
    """The configured comparison set's libraries read verbatim (no duplicate-gene summing)."""
    p = cfg["provenance"]
    samples = cfg["gse175889"]["datasets"][p["gse138027"]["compare_to"]]["samples"]
    libs, conditions = {}, {}
    for cond, gsm in samples.items():
        df = pd.read_csv(single_file(gse_dir, gsm), index_col=0)
        bcs = core_barcodes(df.columns, p["gse175889_barcode_regex"], gsm)
        libs[gsm] = Library(gsm, bcs, pd.Index(df.index.astype(str)), integer_counts(df.to_numpy().T, gsm))
        conditions[gsm] = cond
    return libs, conditions


def pseudobulk_sets(cfg: dict, gse_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """run_all's construction, recomputed: per dataset QC + clustering + annotation, then target-cell pseudobulk per
    deposited library (columns ``<set>|<condition>``); naive libraries get per-cell QC + frozen panels (no
    clustering). One genes x libraries frame, NaN where a library's dataset does not measure the gene. Also the
    per-library cell counts (pre-QC, post-QC all cell types, gated target cells)."""
    from fbr_meta.core import annotate, preprocess
    from fbr_meta.loaders import load_gse175889_dataset, load_gse175889_sample

    g, p = cfg["gse175889"], cfg["provenance"]
    seed = int(cfg["seed"])
    sets = {name: (spec["target"], spec["samples"]) for name, spec in g["datasets"].items()}
    sets[g["fibroblast_6wk"]["name"]] = ("Fibroblast", g["fibroblast_6wk"]["samples"])
    cols: dict[str, pd.Series] = {}
    cells = []
    for name, (target, samples) in sets.items():
        logger.info("Provenance: re-annotating %s", name)
        raw = load_gse175889_dataset(gse_dir, samples)
        pre = raw.obs["condition"].value_counts()
        adata = preprocess(raw, cfg)
        annotate(adata, cfg["markers"], seed=seed)
        post = adata.obs["condition"].value_counts()
        keep = adata[adata.obs["cell_type"] == target]
        for cond, gsm in samples.items():
            sub = keep[keep.obs["condition"] == cond]
            cols[f"{name}|{cond}"] = pd.Series(
                np.asarray(sub.layers["counts"].sum(axis=0)).ravel(), index=sub.var_names
            )
            cells.append(
                {"gsm": gsm, "library_set": name, "condition": cond, "target": target}
                | {"n_cells_pre_qc": int(pre.get(cond, 0)), "n_cells_post_qc": int(post.get(cond, 0))}
                | {"n_gated": sub.n_obs}
                | {"gating": "cluster annotation (run_all)"}
            )
    naive_cond = p["naive_condition"]
    for name, gsm in p["naive"].items():
        target = sets[name][0]
        n_pre, n_post, n_gated, summed = gate_cells(load_gse175889_sample(gse_dir, gsm, naive_cond), cfg, target)
        cols[f"{name}|{naive_cond}"] = summed
        cells.append(
            {"gsm": gsm, "library_set": name, "condition": naive_cond, "target": target}
            | {"n_cells_pre_qc": n_pre, "n_cells_post_qc": n_post, "n_gated": n_gated}
            | {"gating": "per-cell frozen marker panels"}
        )
    # Outer join: a gene a library's dataset does not measure is NaN (unavailable), never a zero count.
    pb = pd.DataFrame(cols).astype("Int64")
    return pb.sort_index(), pd.DataFrame(cells)


def heavy(cfg: dict, data_dir: Path, gse_dir: Path, cache: Path | None) -> dict[str, pd.DataFrame]:
    """The heavy parses, from ``cache`` when complete; ``cache=None`` (``--no-cache``) recomputes in memory."""
    if cache is not None and cache_complete(cache):
        logger.info("Provenance cache hit: %s", cache)
        return read_cache(cache)
    a_libs, a_cond = read_deposit_gse138027(cfg, data_dir)
    b_libs, b_cond = read_deposit_gse175889(cfg, gse_dir)
    identity = match_matrices(a_libs, b_libs, a_cond, b_cond)
    del a_libs, b_libs
    pb, cells = pseudobulk_sets(cfg, gse_dir)
    result = {"identity.csv": identity, "library_cells.csv": cells, "pseudobulk.csv": pb}
    if cache is not None:
        write_cache(cache, result)
        # Read back so a cache hit and a fresh run produce byte-identical outputs.
        return read_cache(cache)
    return result


def cache_complete(cache: Path) -> bool:
    return all((cache / f).is_file() for f in CACHED)


def write_cache(cache: Path, result: dict[str, pd.DataFrame]) -> None:
    """Stage in a private directory next to ``cache`` and rename it into place. Only this invocation's staging
    directory is ever removed; a cache another invocation completed meanwhile is kept (same key, same content)."""
    cache.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=f"{cache.name}.tmp-", dir=cache.parent))
    try:
        for f, df in result.items():
            df.to_csv(tmp / f, index=f == "pseudobulk.csv")
        if cache.exists() and not cache_complete(cache):
            shutil.rmtree(cache)  # an incomplete cache (e.g. a file deleted by hand)
        try:
            tmp.rename(cache)
        except OSError:
            if not cache_complete(cache):
                raise
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def read_cache(cache: Path) -> dict[str, pd.DataFrame]:
    out = {f: pd.read_csv(cache / f) for f in CACHED if f != "pseudobulk.csv"}
    out["identity.csv"] = out["identity.csv"].astype({"n_mismatch": "Int64", "max_abs_diff": "Int64"})
    out["pseudobulk.csv"] = pd.read_csv(cache / "pseudobulk.csv", index_col=0).astype("Int64")
    return out


# ---------------------------------------------------------------- audits


def scenario_notes(cfg: dict, outcome: str) -> pd.DataFrame:
    """Annotation per Label Scenario, conditional on the Cross-Deposit Identity outcome (ADR-0012)."""
    ls = label_scenarios(cfg)
    rel = {
        "diagonal_identical": "requires an error already present in the 2019 GSE138027 deposit, which is "
        "cell-for-cell identical to Macrophage_sorted under the deposited labels",
        "off_diagonal_identical": "GSE138027 holds the same cells as Macrophage_sorted under different condition "
        "labels, so the 2019 and 2021 deposits disagree about which library is which",
    }.get(
        outcome,
        f"GSE138027 is not cell-for-cell identical to Macrophage_sorted ({outcome}); the 2019 deposit "
        "neither confirms nor excludes this relabelling",
    )
    # The role prefix follows is_primary: a depositor record may move the primary scenario (ADR-0010).
    notes = {
        "as_deposited": "labels as deposited on GEO. Only a depositor record changes the primary scenario "
        "(ADR-0010); the Provenance Audit annotates, never selects (ADR-0012).",
        "cd45_rotated": "relabels CD45_young and CD45_old by the inverse audit rotation; not supported or selected "
        "by the Provenance Audit.",
        "sorted_rotated": f"relabels Macrophage_sorted by the audit rotation; {rel}.",
    }
    rows = [
        {
            "label_scenario": s,
            "is_primary": s == ls.primary,
            "gse138027_outcome": outcome,
            "provenance_note": ("Primary Label Scenario: " if s == ls.primary else "Sensitivity: ")
            + notes.get(s, "not selected by the Provenance Audit."),
        }
        for s in ls.scenarios
    ]
    return pd.DataFrame(rows)


def existing_audit_reproduced(out: Path, injection: pd.DataFrame) -> bool | None:
    """Whether the naive-free, subset-centred P(4,3) rows equal run_all's six-permutation audit (None: absent)."""
    path = out / EXISTING_AUDIT
    if not path.is_file():
        return None
    old = pd.read_csv(path)
    new = injection[(injection["centering"] == "subset") & ~injection["uses_naive"]]
    cols = ["target_set", "mapping_ref_to_target", "mean_spearman_rho", "min_spearman_rho"]
    key = ["target_set", "mapping_ref_to_target"]
    a = old[cols].sort_values(key).reset_index(drop=True)
    b = new[cols].sort_values(key).reset_index(drop=True)
    return bool(a.shape == b.shape and (a.astype(str).to_numpy() == b.astype(str).to_numpy()).all())


def run_audits(cfg: dict, parsed: dict[str, pd.DataFrame], soft_text: str, data_dir: Path) -> dict:
    p, g = cfg["provenance"], cfg["gse175889"]
    ls = label_scenarios(cfg)
    naive_cond, expect = p["naive_condition"], p["naive_expectation"]
    conditions = list(g["datasets"][ls.sorted_set]["samples"])
    if expect not in conditions:
        raise ValueError(f"provenance.naive_expectation {expect!r} is not one of the conditions {conditions}")
    four = [*conditions, naive_cond]
    n_top, min_gated = int(p["top_var_genes"]), int(p["min_gated_cells"])
    cells = parsed["library_cells.csv"].set_index("gsm")
    pb = parsed["pseudobulk.csv"]

    identity = parsed["identity.csv"]
    outcome = identity_outcome(identity)

    soft = parse_soft(soft_text)
    table2 = pd.read_excel(data_dir / p["cherry_table2"])
    table5 = table5_totals(pd.read_csv(data_dir / p["cherry_table5"], index_col=0))
    ages = age_audit(
        p["cd45_libraries"],
        soft,
        cells["n_cells_pre_qc"].to_dict(),
        cells["n_cells_post_qc"].to_dict(),
        table2,
        table5,
        table2_harvest=p["table2_harvest"],
        table2_isolation=p["table2_isolation"],
    )

    def anchor(lib_set: str, role: str) -> pd.DataFrame:
        # The set's own four libraries only: no gene intersection with other ages or time points.
        gsm = p["naive"][lib_set]
        df = naive_anchor_audit(pb, lib_set, conditions, naive_cond, expect)
        df.insert(0, "role", role)
        df["naive_gsm"] = gsm
        df["n_cells_pre_qc"] = int(cells.at[gsm, "n_cells_pre_qc"])
        df["n_cells_post_qc"] = int(cells.at[gsm, "n_cells_post_qc"])
        df["n_gated"] = int(cells.at[gsm, "n_gated"])
        df["low_power"] = df["n_gated"] < min_gated
        return df[ANCHOR_COLUMNS]

    fib_sets = [g["primary"]["Fibroblast"], g["fibroblast_6wk"]["name"]]
    anchors = pd.concat(
        [anchor(s, "primary") for s in ls.cd45_sets] + [anchor(s, "diagnostic") for s in fib_sets],
        ignore_index=True,
    )

    # P(4,3): the label audit's nine libraries on their shared genes (run_all's construction, so library sizes and
    # the top-variable genes are the six-permutation audit's); the naive libraries join on those genes as measured
    # (NaN where unavailable, never zero-filled).
    nine = [f"{s}|{c}" for s in (ls.sorted_set, *ls.cd45_sets) for c in conditions]
    mac = available(pb, nine)
    mac = mac.join(pb.loc[mac.index, [f"{s}|{naive_cond}" for s in ls.cd45_sets]])
    mac_genes = top_variable_genes(mac[nine], n_top)
    injection = pd.concat(
        [
            injection_audit(mac, mac_genes, ls.sorted_set, s, conditions, four, centering).assign(
                primary=centering == "subset"
            )
            for s in ls.cd45_sets
            for centering in ("subset", "all")
        ],
        ignore_index=True,
    )
    young, old = ls.cd45_sets  # config order; the 4! audit maps the first set's libraries onto the second's
    six = [f"{s}|{c}" for s in (young, old) for c in conditions]
    cd45 = available(pb, six)
    cd45 = cd45.join(pb.loc[cd45.index, [f"{s}|{naive_cond}" for s in (young, old)]])
    cd45_genes = top_variable_genes(cd45[six], n_top)
    perm = permutation_audit(cd45, cd45_genes, young, old, four)
    return {
        "identity": identity,
        "outcome": outcome,
        "ages": ages,
        "tables_age_relation": tables_age_relation(ages),
        "anchors": anchors,
        "injection": injection,
        "perm": perm,
        "notes": scenario_notes(cfg, outcome),
        "universe": {
            "macrophage_label_audit_genes": len(mac),
            "cd45_young_old_genes": len(cd45),
            "pseudobulk_genes_any_library": len(pb),
        },
    }


ANCHOR_COLUMNS = [
    "role",
    "library_set",
    "condition",
    "rmsd_log_cpm",
    "centred_pearson",
    "n_genes_available",
    "n_shared_genes",
    "rank",
    "closest",
    "tie",
    "expectation",
    "matches_expectation",
    "centred_rank",
    "naive_gsm",
    "n_cells_pre_qc",
    "n_cells_post_qc",
    "n_gated",
    "low_power",
]


def summary_table(res: dict, reproduced: bool | None, pinned: bool) -> pd.DataFrame:
    """Long table (Supplementary Table S8): scenario annotations plus the headline result of every audit. Tied
    rank-1 mappings are all listed (``" | "``-joined); undefined ranks read ``undetermined``."""
    NA = SCENARIO_INDEPENDENT
    rows = [
        {"section": "scenario_annotation", "item": r.label_scenario, "label_scenario": r.label_scenario}
        | {"value": r.provenance_note}
        for r in res["notes"].itertuples()
    ]

    def add(section: str, item: str, value: object) -> None:
        rows.append({"section": section, "item": item, "label_scenario": NA, "value": value})

    add("cross_deposit_identity", "outcome", res["outcome"])
    for r in res["identity"][res["identity"]["same_condition_label"]].itertuples():
        add("cross_deposit_identity", f"{r.condition_a}:{r.library_a}~{r.library_b}", r.identical_modulo_zero_genes)
    for r in res["ages"].itertuples():
        add("age_audit", f"{r.gsm} {r.title} (GEO age {r.geo_age})", r.classification)
    for cond, rel in (
        res["ages"].drop_duplicates("condition")[["condition", "table2_vs_table5"]].itertuples(index=False)
    ):
        add("age_audit_table2_vs_table5", cond, rel)
    add("age_audit_table2_vs_table5", "overall", res["tables_age_relation"])
    for (role, s), grp in res["anchors"].groupby(["role", "library_set"], sort=False):
        top = grp.iloc[0]
        add(
            f"naive_anchor_{role}",
            s,
            f"closest={top.closest}; matches_expectation={top.matches_expectation}; "
            f"n_gated={top.n_gated}; low_power={top.low_power}",
        )
    for s, grp in res["injection"][res["injection"]["primary"]].groupby("target_set", sort=False):
        add("injection_audit_subset_centred", s, f"rank1: {rank1_mappings(grp)}")
        add("injection_audit_subset_centred", f"{s} identity rank", rank_text(_identity_rank(grp), len(grp)))
    add("young_old_permutation_audit", "rank1", rank1_mappings(res["perm"]))
    add("young_old_permutation_audit", "identity rank", rank_text(_identity_rank(res["perm"]), len(res["perm"])))
    add("checks", "existing_six_permutation_audit_reproduced", reproduced)
    add("checks", "inputs_pinned", pinned)
    return pd.DataFrame(rows)


def _identity_rank(df: pd.DataFrame) -> object:
    return df.loc[df["is_identity"], "rank"].iloc[0]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, default=Path("data"))
    ap.add_argument("--gse175889", type=Path, default=Path("data/GSE175889_RAW"))
    ap.add_argument("--out", type=Path, default=Path("results_v3"))
    ap.add_argument("--config", type=Path, default=None)
    ap.add_argument("--cache", type=Path, default=Path("cache/provenance"))
    ap.add_argument("--no-cache", action="store_true", help="Recompute the heavy parses (cache is left untouched)")
    ap.add_argument("--checksums", type=Path, default=Path("data/SHA256SUMS"))
    ap.add_argument(
        "--allow-unpinned",
        action="store_true",
        help="Skip the SHA256SUMS check (synthetic inputs in tests); recorded, and export_release refuses the audit",
    )
    args = ap.parse_args()

    since = start_time()
    config_path = args.config or DEFAULT_CONFIG
    cfg = load_config(config_path)
    out = args.out.expanduser()
    prov_inputs = provenance_input_files(cfg, args.data, args.gse175889)
    shared = dataset_files(cfg, args.gse175889)
    absent = sorted(str(p) for p in (prov_inputs | shared).values() if not p.is_file())
    if absent:
        raise SystemExit("Provenance inputs not found (see README):\n  " + "\n  ".join(absent))
    all_inputs = prov_inputs | shared
    hashes = {k: sha256_file(p) for k, p in all_inputs.items()}
    info = verify_run(out, config_path, hashes, sorted(shared))
    pinned = not args.allow_unpinned
    if pinned:
        verify_pinned(prov_inputs, args.checksums, hashes)
    else:
        logger.warning("--allow-unpinned: inputs not checked against %s; export_release refuses this", args.checksums)
    key = cache_key(hashes, cfg)
    cache = None if args.no_cache else args.cache / key

    parsed = heavy(cfg, args.data, args.gse175889, cache)
    soft_path = args.data / cfg["provenance"]["soft"]
    with gzip.open(soft_path, "rt", encoding="utf-8") if soft_path.suffix == ".gz" else soft_path.open() as fh:
        soft_text = fh.read()
    res = run_audits(cfg, parsed, soft_text, args.data)
    reproduced = existing_audit_reproduced(out, res["injection"])

    dest = out / OUT_DIR
    dest.mkdir(parents=True, exist_ok=True)
    for name in OUTPUTS:
        (dest / name).unlink(missing_ok=True)
    res["identity"].to_csv(dest / "gse138027_identity.csv", index=False)
    res["ages"].to_csv(dest / "age_audit.csv", index=False)
    res["anchors"].to_csv(dest / "naive_anchor_audit.csv", index=False)
    res["injection"].to_csv(dest / "naive_injection_audit.csv", index=False)
    res["perm"].to_csv(dest / "cd45_young_old_permutation_audit.csv", index=False)
    res["notes"].to_csv(dest / "scenario_annotations.csv", index=False)
    summary_table(res, reproduced, pinned).to_csv(dest / "provenance_summary.csv", index=False)
    summary = {
        "gse138027_outcome": res["outcome"],
        "tables_age_relation": res["tables_age_relation"],
        "existing_six_permutation_audit_reproduced": reproduced,
        "inputs_pinned": pinned,
        "run_id": info.get("run_id"),
        "config_sha256": info["config_sha256"],
        "naive_expectation": cfg["provenance"]["naive_expectation"],
        "gene_universe": res["universe"],
        "cache_key": key,
        "cache_schema_version": CACHE_SCHEMA_VERSION,
        "input_sha256": dict(sorted(hashes.items())),
    }
    (dest / "provenance_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    expected = [dest / name for name in OUTPUTS]
    record_outputs(out, out, "results", "provenance", since, only=expected)
    if (out / "run_manifest.json").is_file():
        recorded = {(e["path"], e["producer"]) for e in load_manifest(out)["files"]}
        missing = [n for n in OUTPUTS if (f"{OUT_DIR}/{n}", "provenance") not in recorded]
        if missing:
            raise RuntimeError(f"Provenance outputs missing from the run manifest: {missing}")
    logger.info("Provenance Audit: GSE138027 %s; outputs in %s", res["outcome"], dest)


def _load(name: str):
    """Import another script as a module (for tests and checksum_inputs)."""
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load scripts/{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


if __name__ == "__main__":
    main()
