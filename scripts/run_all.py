#!/usr/bin/env python3
"""End-to-end reproducible runner for the FBR scRNA-seq meta-analysis."""

from __future__ import annotations

# Before anything imports numba (scanpy, decoupler): a fresh Numba cache for this run (ADR-0013). Only when run as a
# script; tests that load this module in-process get NUMBA_CACHE = None and record that.
if __name__ == "__main__":
    from fbr_meta.numba_cache import use_private_numba_cache

    NUMBA_CACHE = use_private_numba_cache()
else:
    NUMBA_CACHE = None

import argparse
import hashlib
import importlib
import json
import logging
import platform
import subprocess
import uuid
from datetime import datetime
from importlib.metadata import PackageNotFoundError, version
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import spearmanr

from fbr_meta.config import (
    DEFAULT_CONFIG,
    SCENARIO_INDEPENDENT,
    AxisContrast,
    LabelScenarios,
    axis_contrasts,
    downsampling_contrasts,
    label_scenarios,
    load_config,
)
from fbr_meta.core import (
    add_concordance,
    annotate,
    annotate_labels,
    annotation_sensitivity_effects,
    cell_type_reassignment,
    contaminant_source_bound,
    contrast_effects,
    detect_doublets,
    directional_retention,
    doublet_call_column,
    downsample_de_stability,
    equal_cell_target,
    filter_monocyte_like,
    mural_reassignment,
    preprocess,
    resolve_anchors,
    run_de,
    score_programs,
    severity_directions,
    tipping_fractions,
    variant_markers,
)
from fbr_meta.enrichment import hallmark_enrichment, load_gmt, load_hcop_human_to_mouse, translate_gene_sets
from fbr_meta.loaders import (
    load_10x_tar,
    load_dense_txt,
    load_gse175889_dataset,
    resolve_data_dir,
)
from fbr_meta.pseudobulk import run_pseudobulk_deseq
from fbr_meta.run_manifest import record_outputs, start_manifest, start_time
from fbr_meta.selfcheck import WilcoxonSelfCheckError, wilcoxon_self_check
from fbr_meta.stats import (
    apply_label_scenario,
    diagnose_contrast_rotation,
    diagnose_label_alignment,
    implant_vs_saline_sets,
    label_scenario_summary,
    pair_stats,
    rank_label_mappings,
    recurrence,
    run_decoupler_activity,
    severity_gene_support,
)
from fbr_meta.timecourse import classify_timecourse

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

# Study tag of the primary discovery cohort in the long DE table and in cross_study_axes.
PRIMARY_STUDY = "GSE175889"
PACKAGES = ("scanpy", "anndata", "numpy", "pandas", "scipy", "pydeseq2", "decoupler")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


REPO_ROOT = Path(__file__).resolve().parents[1]


def git_state(repo: Path = REPO_ROOT) -> tuple[str | None, bool | None]:
    """Commit of the code checkout running this script (not of the working directory), and whether its tree has
    uncommitted or untracked changes."""

    def _git(*cmd: str) -> str:
        return subprocess.run(["git", "-C", str(repo), *cmd], capture_output=True, text=True, check=True).stdout.strip()

    try:
        return _git("rev-parse", "HEAD"), bool(_git("status", "--porcelain"))
    except (OSError, subprocess.CalledProcessError):
        return None, None


def input_files(cfg: dict, gse_dir: Path, data_dir: Path, gmt_path: Path, hcop_path: Path) -> dict[str, Path]:
    inputs = {"hallmark_gmt": gmt_path, "hcop_mouse": hcop_path}
    g175 = cfg["gse175889"]
    sample_sets = [spec["samples"] for spec in g175["datasets"].values()] + [g175["fibroblast_6wk"]["samples"]]
    for samples in sample_sets:
        for gsm in samples.values():
            for hit in sorted(gse_dir.glob(f"{gsm}_*.csv.gz")):
                inputs[f"GSE175889/{hit.name}"] = hit
    for study, spec in cfg["external_studies"].items():
        for key in ("counts", "meta", "tar"):
            if key in spec:
                inputs[f"{study}/{spec[key]}"] = data_dir / spec[key]
    return inputs


def run_info(
    config_path: Path,
    inputs: dict[str, Path],
    with_decoupler: bool,
    git: tuple[str | None, bool | None],
    self_check: dict | None = None,
) -> dict:
    """Provenance recorded at the start of a run: environment, git state (read once, before any write, by
    :func:`git_state`), input / config checksums, the Numba cache in use and the Wilcoxon self-check result
    (ADR-0013). ``run_id`` ties the record to ``run_manifest.json``."""
    versions = {}
    for pkg in PACKAGES:
        try:
            versions[pkg] = version(pkg)
        except PackageNotFoundError:
            versions[pkg] = None
    commit, dirty = git
    return {
        "run_id": uuid.uuid4().hex,
        "completed": False,
        "started_at": now_iso(),
        "finished_at": None,
        "python": platform.python_version(),
        "packages": versions,
        "git_commit": commit,
        "git_dirty": dirty,
        "with_decoupler": with_decoupler,
        "numba_cache": NUMBA_CACHE.record() if NUMBA_CACHE is not None else {"private": False},
        "wilcoxon_self_check": self_check,
        "config_sha256": sha256_file(config_path),
        "input_sha256": {name: sha256_file(p) if p.is_file() else None for name, p in inputs.items()},
    }


def now_iso() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def write_run_info(out: Path, info: dict) -> None:
    (out / "run_info.json").write_text(json.dumps(info, indent=2) + "\n")


def check_git_state(commit: str | None, dirty: bool | None, require_clean: bool) -> None:
    """Warn loudly on a dirty or unknown tree; with ``require_clean`` refuse to run instead. Called before the run
    writes anything (output directories, extracted inputs), so an aborted run leaves no trace."""
    if dirty is False:
        return
    state = "has uncommitted or untracked changes" if dirty else "could not be read (not a git checkout?)"
    msg = f"The working tree {state}; these outputs will not be traceable to commit {commit}"
    if require_clean:
        raise SystemExit(f"--require-clean: {msg}. Commit or stash the changes and rerun.")
    logger.warning("!" * 80)
    logger.warning(msg)
    logger.warning("!" * 80)


def startup_self_check(with_decoupler: bool) -> dict:
    """Import decoupler first when the run will use it (the crash it triggers needs it loaded), then check scanpy's
    Wilcoxon test against scipy (ADR-0013). Runs before any output is written, so a failed check leaves no trace."""
    if with_decoupler:
        importlib.import_module("decoupler")
    try:
        result = wilcoxon_self_check()
    except WilcoxonSelfCheckError as e:
        raise SystemExit(f"Startup self-check failed: {e}") from e
    logger.info("Wilcoxon self-check passed (%s)", ", ".join(result["cases"]))
    return result


def finish_run_info(out: Path, info: dict) -> None:
    """Mark the run complete; written last, so ``completed: true`` means every output above was written."""
    write_run_info(out, {**info, "completed": True, "finished_at": now_iso()})


def cell_counts(adata, dataset: str) -> pd.DataFrame:
    tab = pd.crosstab(adata.obs["cell_type"], adata.obs["condition"])
    return (
        tab.reset_index().melt(id_vars="cell_type", var_name="condition", value_name="n_cells").assign(dataset=dataset)
    )


def program_summary(adata, dataset: str) -> pd.DataFrame:
    cols = [c for c in adata.obs.columns if c.startswith("prog_")]
    obs = adata.obs[["condition", *cols]]
    mean = obs.groupby("condition", observed=True)[cols].mean().stack().rename("mean_score")
    frac = (obs[cols] > 0).groupby(obs["condition"], observed=True).mean().stack().rename("frac_above_zero")
    summary = pd.concat([mean, frac], axis=1).reset_index()
    summary.columns = ["condition", "program", "mean_score", "frac_above_zero"]
    summary["program"] = summary["program"].str.removeprefix("prog_")
    return summary.assign(dataset=dataset)


def library_pair_rho(de: pd.DataFrame, cell_type: str = "Macrophage") -> pd.DataFrame:
    d = de[de["cell_type"] == cell_type]
    rows = []
    for contrast, g in d.groupby("contrast"):
        wide = g.pivot_table(index="gene", columns="dataset", values="log2FC")
        for a, b in combinations(sorted(wide.columns), 2):
            pair = wide[[a, b]].dropna()
            rows.append(
                {
                    "contrast": contrast,
                    "dataset_a": a,
                    "dataset_b": b,
                    "n_genes": len(pair),
                    "spearman_rho": round(float(spearmanr(pair[a], pair[b])[0]), 4),
                }
            )
    return pd.DataFrame(rows)


def process_external(
    name: str, spec: dict, data_dir: Path, cfg: dict, out: Path, counts: list[pd.DataFrame]
) -> tuple[pd.DataFrame | None, sc.AnnData]:
    """Load, preprocess and annotate one external study, then run its DE contrasts (None if it has none)."""
    logger.info("=== External study %s ===", name)
    seed = int(cfg["seed"])
    adata = (load_dense_txt if spec["loader"] == "dense_txt" else load_10x_tar)(data_dir, spec)
    adata.obs["condition"] = pd.Categorical(
        adata.obs["condition"], categories=list(dict.fromkeys(spec["conditions"].values()))
    )
    adata = preprocess(adata, cfg)
    annotate(adata, cfg["markers"], seed=seed).to_csv(out / "meta" / f"annotation_{name}.csv")
    counts.append(cell_counts(adata, name))
    if "author_label" in adata.obs:
        pd.crosstab(adata.obs["cell_type"], adata.obs["author_label"]).to_csv(
            out / "meta" / f"annotation_vs_authors_{name}.csv"
        )
    frames = []
    for target, c_list in spec["contrasts"].items():
        keep = adata[adata.obs["cell_type"] == target].copy()
        d = run_de(keep, name, target, [tuple(c) for c in c_list], cfg["de"])
        if not d.empty:
            frames.append(d)
    if not frames:
        logger.info("%s: annotation check only, no DE contrasts", name)
        return None, adata
    df = pd.concat(frames, ignore_index=True).assign(study=name)
    df.to_csv(out / "meta" / f"DE_{name}.csv", index=False)
    return df, adata


def severity_axis_pair(cfg: dict) -> tuple[AxisContrast, AxisContrast]:
    """The two severity-axis contrasts (primary study first), read only from ``cross_study_axes.severity``."""
    items = axis_contrasts(cfg, "severity")
    primary = [ax for ax in items if ax.study == PRIMARY_STUDY]
    external = [ax for ax in items if ax.study != PRIMARY_STUDY]
    if len(items) != 2 or len(primary) != 1 or len(external) != 1 or items[0].study != PRIMARY_STUDY:
        raise ValueError(
            f"cross_study_axes.severity must list exactly one {PRIMARY_STUDY} entry, then exactly one external-study "
            f"entry; got {items}"
        )
    return primary[0], external[0]


def axis_dataset_name(cfg: dict, ax: AxisContrast) -> str:
    """Dataset label used for an axis study: the primary macrophage library set for GSE175889, else the study."""
    return cfg["gse175889"]["primary"]["Macrophage"] if ax.study == PRIMARY_STUDY else ax.study


def retention_row(analysis: str, retention: pd.Series, same_sign: pd.Series) -> dict:
    """Summary of per-gene direction-aware retention (fraction of repeats significant in the expected direction).

    For multi-dataset analyses (severity axis: both studies; fibroblast persistence: both time points) the per-gene
    ``retention`` passed in is the MINIMUM over datasets of each dataset's marginal retention frequency, since the
    datasets are downsampled in independent repeats with no pairing. It is an upper bound on, not an estimate of,
    the joint frequency of being retained in all datasets in the same repeat; ``retention_estimator`` says so."""
    return {
        "analysis": analysis,
        "retention_estimator": "min_over_datasets_of_marginal_frequency",
        "n_baseline": len(retention),
        "median_retention_rate": round(float(retention.median()), 3) if len(retention) else np.nan,
        "n_retained_ge_80pct": int((retention >= 0.8).sum()),
        "n_retained_100pct": int((retention >= 1.0).sum()),
        "median_frac_same_sign": round(float(same_sign.median()), 3) if same_sign.notna().any() else np.nan,
    }


def doublet_removal_effects(
    mac: sc.AnnData,
    dataset: str,
    ax: AxisContrast,
    severity_dirs: dict[str, int],
    multipliers: list[float],
    de_cfg: dict,
) -> pd.DataFrame:
    """Per severity gene, axis-contrast log2FC with no cells removed (multiplier 0) and after removing each
    multiplier's Scrublet calls; detection change is relative to no removal, significance is descriptive.

    ``log2FC`` and detection are measured directly (:func:`contrast_effects`), so a gene that falls below the DE
    detection cutoff after removal keeps its signed effect and ``direction_kept``; only ``sig_descriptive`` is NA
    for genes ``run_de`` does not test. ``direction_kept`` is NA only if a contrast arm has no cells.

    ``n_removed`` counts calls only among cells of the contrast (``n_removed_group`` + ``n_removed_ref``); calls
    in other conditions of the same dataset do not affect the axis contrast and are not counted."""
    padj_cut, lfc_cut = float(de_cfg["padj_cut"]), float(de_cfg["lfc_cut"])
    genes = sorted(severity_dirs)
    cond = mac.obs["condition"].astype(str).to_numpy()
    in_grp, in_ref = cond == ax.group, cond == ax.ref
    frames, base_pct_diff = [], None
    for mult in [0.0, *[float(m) for m in multipliers]]:
        drop = mac.obs[doublet_call_column(mult)].to_numpy(dtype=bool) if mult else np.zeros(mac.n_obs, dtype=bool)
        kept = mac[~drop].copy()
        eff = contrast_effects(kept, ax.group, ax.ref, genes, float(de_cfg["pseudocount_cp10k"]))
        lfc, pct_diff = eff["log2FC"], eff["pct_expr_group"] - eff["pct_expr_ref"]
        de = run_de(kept, dataset, "Macrophage", [(ax.group, ax.ref)], de_cfg)
        padj = de.set_index("gene")["p_adj_BH"].reindex(genes) if not de.empty else pd.Series(np.nan, index=genes)
        if base_pct_diff is None:
            base_pct_diff = pct_diff
        expected = pd.Series({g: severity_dirs[g] * ax.sign for g in genes})
        tested = padj.notna()
        sig = (padj < padj_cut) & (lfc.abs() >= lfc_cut)
        kept_dir = np.where(lfc.notna(), np.sign(lfc) == expected, pd.NA)
        frames.append(
            pd.DataFrame(
                {
                    "dataset": dataset,
                    "gene": genes,
                    "multiplier": mult,
                    "n_removed": int((drop & (in_grp | in_ref)).sum()),
                    "n_removed_group": int((drop & in_grp).sum()),
                    "n_removed_ref": int((drop & in_ref).sum()),
                    "expected_sign": expected.to_numpy(),
                    "log2FC": lfc.to_numpy(),
                    "direction_kept": pd.array(kept_dir, dtype="boolean"),
                    "detection_change": (pct_diff - base_pct_diff).to_numpy(),
                    "sig_descriptive": pd.array(np.where(tested, sig, pd.NA), dtype="boolean"),
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def tag(df: pd.DataFrame, scenario: str) -> pd.DataFrame:
    """``df`` with a ``label_scenario`` column: a Label Scenario, or ``SCENARIO_INDEPENDENT`` for rows no scenario
    can change."""
    return df.assign(label_scenario=scenario)


def scenario_view(obj, library_set: str, scenario: str, ls: LabelScenarios, cfg: dict):
    """``obj`` relabelled under ``scenario``; the object itself (no copy) when the scenario leaves the set alone."""
    cmap = ls.condition_map(library_set, scenario)
    if all(k == v for k, v in cmap.items()):
        return obj
    return apply_label_scenario(obj, library_set, scenario, cfg)


def write_optional(frames: list[pd.DataFrame], path: Path, scenario: str | None = None) -> None:
    """Write an optional analysis's output (tagged with ``scenario`` if given), or delete a stale copy from an
    earlier run when the analysis is disabled, so collect_numbers.py never republishes it."""
    if frames:
        df = pd.concat(frames, ignore_index=True)
        (tag(df, scenario) if scenario is not None else df).to_csv(path, index=False)
    elif path.exists():
        logger.info("Analysis disabled: removing stale %s", path)
        path.unlink()


def expand_condition_tables(
    df: pd.DataFrame, label_sets: set[str], ls: LabelScenarios, cfg: dict
) -> pd.DataFrame:
    """Per-condition summary rows (``dataset``, ``condition``) built once on deposited labels, expanded to one copy
    per Label Scenario for the macrophage Library Sets the scenarios relabel. These summaries group cells by
    condition and a scenario only permutes a whole library's label, so relabelling the summary rows equals
    recomputing them from relabelled cells. Rows of any other dataset are tagged ``SCENARIO_INDEPENDENT``."""
    dep = df["dataset"].isin(label_sets)
    frames = [tag(df[~dep], SCENARIO_INDEPENDENT)]
    for scen in ls.scenarios:
        for name, g in df[dep].groupby("dataset", sort=False):
            frames.append(tag(apply_label_scenario(g, name, scen, cfg), scen))
    return pd.concat(frames, ignore_index=True)


def aggregate_pseudobulk(keep, name: str, conditions, cols: dict, meta: list) -> None:
    """Add one summed-count pseudobulk column per condition library of ``name`` (keys ``{name}|{condition}``,
    always the DEPOSITED condition: scenarios relabel the meta table, never the library identity)."""
    for cond in conditions:
        sub = keep[keep.obs["condition"] == cond]
        key = f"{name}|{cond}"
        cols[key] = pd.Series(np.asarray(sub.layers["counts"].sum(axis=0)).ravel(), index=sub.var_names)
        meta.append({"sample": key, "library_set": name, "condition": cond, "n_cells": sub.n_obs})


def relabel_pseudobulk_meta(meta: pd.DataFrame, scenario: str, cfg: dict) -> pd.DataFrame:
    return pd.concat(
        [apply_label_scenario(g, lib, scenario, cfg) for lib, g in meta.groupby("library_set", sort=False)],
        ignore_index=True,
    )


def severity_axis_robustness(
    cfg: dict,
    scenario: str,
    keep_primary: sc.AnnData,
    axis_full: dict[str, sc.AnnData],
    axis_by_ds: dict[str, AxisContrast],
    severity_dirs: dict[str, int],
    doublet_calls: dict[str, tuple[sc.AnnData, pd.DataFrame]],
    primary_mac: str,
) -> dict[str, pd.DataFrame]:
    """Every robustness analysis that depends on the primary macrophage set's labels or on the severity genes,
    for one Label Scenario: monocyte sweeps, contamination sensitivity (ADR-0011) and severity-axis downsampling.

    ``doublet_calls`` holds Scrublet output per axis dataset computed once on deposited labels (calls do not depend
    on labels); the primary set's copy is relabelled here. Returns untagged frames keyed by output file stem."""
    de_cfg, rob, seed = cfg["de"], cfg["robustness"], int(cfg["seed"])
    contrasts_175 = [tuple(c) for c in cfg["gse175889"]["contrasts"]]
    res: dict[str, list[pd.DataFrame]] = {}

    def put(key: str, df: pd.DataFrame) -> None:
        res.setdefault(key, []).append(df)

    for thr in rob["monocyte_thresholds"]:
        purified, stats = filter_monocyte_like(
            keep_primary, cfg["programs"]["mac_monocyte_like"], threshold=float(thr), seed=seed
        )
        put("monocyte_filter_retention", stats.assign(monocyte_threshold=float(thr)))
        d = run_de(purified, f"{primary_mac}_purified", "Macrophage", contrasts_175, de_cfg)
        put("sensitivity_monocyte_filtered_DE", d.assign(monocyte_threshold=float(thr)))

    axis_mac = {ds: ad[ad.obs["cell_type"] == "Macrophage"].copy() for ds, ad in axis_full.items()}

    # Non-overlapping (independent) monocyte filter on both severity-axis datasets.
    indep_mono = rob["monocyte_filter_independent"]
    for ds_name, ax in axis_by_ds.items():
        for thr in rob["monocyte_thresholds"]:
            purified, stats = filter_monocyte_like(axis_mac[ds_name], indep_mono, threshold=float(thr), seed=seed)
            put("monocyte_filter_independent_retention", stats.assign(dataset=ds_name, monocyte_threshold=float(thr)))
            d = run_de(purified, f"{ds_name}_mono_indep", "Macrophage", [(ax.group, ax.ref)], de_cfg)
            put(
                "sensitivity_monocyte_filtered_independent_DE",
                d.assign(source_dataset=ds_name, monocyte_threshold=float(thr)),
            )

    # Contamination sensitivity (ADR-0011): full-library Scrublet + contaminant-source bound.
    cs_cfg = rob["contaminant_source"]
    # A rotated scenario recomputes the severity genes: drop any anchor that became one, for this scenario only.
    anchors_kept, anchors_dropped = resolve_anchors(
        cs_cfg["anchor_markers"], list(severity_dirs), int(cs_cfg["min_anchors"])
    )
    if anchors_dropped:
        logger.warning("Scenario %s: anchors %s are severity genes; dropped", scenario, anchors_dropped)
    cs_cfg = {**cs_cfg, "anchor_markers": anchors_kept}
    ls = label_scenarios(cfg)
    for ds_name, ax in axis_by_ds.items():
        logger.info("=== Contamination sensitivity: %s (%s) ===", ds_name, scenario)
        ad_dbl, d_stats = doublet_calls[ds_name]
        if ds_name == primary_mac:
            ad_dbl = scenario_view(ad_dbl, primary_mac, scenario, ls, cfg)
            cmap = ls.condition_map(primary_mac, scenario)
            d_stats = d_stats.assign(
                condition=d_stats["condition"].astype(str).map(lambda c, m=cmap: ";".join(m[x] for x in c.split(";")))
            )
        put("doublet_summary", d_stats)
        mac_dbl = ad_dbl[ad_dbl.obs["cell_type"] == "Macrophage"].copy()
        put(
            "doublet_removed_per_gene",
            doublet_removal_effects(mac_dbl, ds_name, ax, severity_dirs, rob["scrublet"]["rate_multipliers"], de_cfg),
        )
        g_df, f_df = contaminant_source_bound(
            axis_full[ds_name],
            "Macrophage",
            cs_cfg,
            severity_dirs,
            ax.sign,
            contrast=(ax.group, ax.ref),
            de_cfg=de_cfg,
            dataset=ds_name,
            seed=seed,
        )
        put("contaminant_source_per_gene", g_df)
        put("contaminant_source_fraction", f_df.assign(anchors_dropped=";".join(anchors_dropped)))
    res["contaminant_source_tipping"] = [tipping_fractions(pd.concat(res["contaminant_source_per_gene"]))]

    # Severity-axis macrophage downsampling: retained when significant in the axis direction in BOTH datasets.
    n_rep = int(rob["downsampling_repeats"])
    per_ds = {}
    for ds_name, ax in axis_by_ds.items():
        r, g = downsample_de_stability(axis_mac[ds_name], ds_name, "Macrophage", ax.group, ax.ref, de_cfg, n_rep, seed)
        put("downsampling_de_stability", r)
        put("downsampling_gene_stability", g)
        per_ds[ds_name] = (g, ax.sign)
    rows = []
    for label_dir, axis_dir in (("severity_mac_up", 1), ("severity_mac_down", -1)):
        genes = sorted(g for g, d in severity_dirs.items() if d == axis_dir)
        retention = pd.concat(
            [directional_retention(g, pd.Series(axis_dir * sign, index=genes)) for g, sign in per_ds.values()], axis=1
        ).min(axis=1)
        same_sign = pd.concat(
            [g.set_index("gene")["frac_same_sign"].reindex(genes) for g, _ in per_ds.values()], axis=1
        ).min(axis=1, skipna=False)
        rows.append(retention_row(label_dir, retention, same_sign))
    put("downsampling_overlap_stability", pd.DataFrame(rows))
    return {k: pd.concat(v, ignore_index=True) for k, v in res.items()}


# pair_stats ``analysis`` label of the cross-study severity-axis comparison (selected by the scenario summary).
SEVERITY_PAIR_ANALYSIS = "B. severity axis"

# Output file (under results_v3/) of each per-scenario robustness frame from severity_axis_robustness().
AXIS_ROBUSTNESS_FILES = {
    "monocyte_filter_retention": "robustness/monocyte_filter_retention.csv",
    "sensitivity_monocyte_filtered_DE": "robustness/sensitivity_monocyte_filtered_DE.csv",
    "monocyte_filter_independent_retention": "robustness/monocyte_filter_independent_retention.csv",
    "sensitivity_monocyte_filtered_independent_DE": "robustness/sensitivity_monocyte_filtered_independent_DE.csv",
    "doublet_summary": "robustness/doublet_summary.csv",
    "doublet_removed_per_gene": "robustness/doublet_removed_per_gene.csv",
    "contaminant_source_per_gene": "robustness/contaminant_source_per_gene.csv",
    "contaminant_source_tipping": "robustness/contaminant_source_tipping.csv",
    "contaminant_source_fraction": "robustness/contaminant_source_fraction.csv",
    "downsampling_de_stability": "robustness/downsampling_de_stability.csv",
    "downsampling_gene_stability": "robustness/downsampling_gene_stability.csv",
    "downsampling_overlap_stability": "robustness/downsampling_overlap_stability.csv",
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path("data"))
    ap.add_argument("--gse175889", type=Path, default=Path("data/GSE175889_RAW"))
    ap.add_argument("--out", type=Path, default=Path("results_v3"))
    ap.add_argument("--config", type=Path, default=None)
    ap.add_argument("--with-decoupler", action="store_true", help="Run PROGENy + CollecTRI ULM")
    ap.add_argument(
        "--require-clean", action="store_true", help="Abort unless the git working tree is clean (release reruns)"
    )
    args = ap.parse_args()

    config_path = args.config or DEFAULT_CONFIG
    cfg = load_config(config_path)
    ls = label_scenarios(cfg)
    gmt_path = Path(cfg["gene_sets"]["hallmark"])
    if not gmt_path.is_file():
        raise SystemExit(f"Hallmark gene sets not found at {gmt_path}; download them from MSigDB (see README)")
    hcop_path = Path(cfg["gene_sets"]["hcop_mouse"])
    if not hcop_path.is_file():
        raise SystemExit(f"HCOP orthology table not found at {hcop_path}; see README for the download URL")
    since = start_time()
    commit, dirty = git_state()
    check_git_state(commit, dirty, args.require_clean)
    self_check = startup_self_check(args.with_decoupler)
    de_cfg = cfg["de"]
    padj_cut, lfc_cut = de_cfg["padj_cut"], de_cfg["lfc_cut"]
    markers = cfg["markers"]
    seed = int(cfg["seed"])
    rob = cfg["robustness"]
    out = args.out.expanduser()
    rob_dir = out / "robustness"
    (out / "meta").mkdir(parents=True, exist_ok=True)
    rob_dir.mkdir(parents=True, exist_ok=True)
    sc.settings.verbosity = 1
    NA = SCENARIO_INDEPENDENT

    gse_dir = resolve_data_dir(args.gse175889)
    inputs = input_files(cfg, gse_dir, args.data, gmt_path, hcop_path)
    info = run_info(config_path, inputs, args.with_decoupler, (commit, dirty), self_check)
    write_run_info(out, info)
    start_manifest(out, info["run_id"])
    contrasts_175 = [tuple(c) for c in cfg["gse175889"]["contrasts"]]
    primary_mac = cfg["gse175889"]["primary"]["Macrophage"]
    primary_fib = cfg["gse175889"]["primary"]["Fibroblast"]

    # ---- Phase 1 (label-independent): load, annotate, fibroblast analyses, external studies ----
    counts, programs, mural_frames = [], [], []
    other_de: list[pd.DataFrame] = []  # GSE175889 DE of non-macrophage targets (scenario-independent)
    pb_cols, pb_meta, fib_pb_cols, fib_pb_meta = {}, [], {}, []
    kept_adatas: dict[str, sc.AnnData] = {}
    mac_keeps: dict[str, sc.AnnData] = {}
    full_primary_mac: sc.AnnData | None = None  # all annotated cells of the primary macrophage set

    def annotate_dataset(adata: sc.AnnData, name: str) -> pd.DataFrame:
        summary = annotate(adata, markers, seed=seed)
        if "Mural" in markers:
            mural_frames.append(mural_reassignment(adata, markers, seed, dataset=name))
        return summary

    for name, spec in cfg["gse175889"]["datasets"].items():
        target = spec["target"]
        samples = spec["samples"]
        logger.info("=== GSE175889 %s (%s) ===", name, target)
        adata = preprocess(load_gse175889_dataset(gse_dir, samples), cfg)
        annotate_dataset(adata, name).to_csv(out / f"annotation_{name}.csv")
        score_programs(adata, cfg["programs"], seed=seed)
        counts.append(cell_counts(adata, name))

        keep = adata[adata.obs["cell_type"] == target].copy()
        kept_adatas[name] = keep
        programs.append(program_summary(keep, name))
        if target == "Macrophage":
            mac_keeps[name] = keep
            aggregate_pseudobulk(keep, name, samples, pb_cols, pb_meta)
            if name == primary_mac:
                full_primary_mac = adata
        else:
            de = run_de(keep, name, target, contrasts_175, de_cfg)
            if not de.empty:
                other_de.append(de)
            if target == "Fibroblast":
                aggregate_pseudobulk(keep, name, samples, fib_pb_cols, fib_pb_meta)

        if name == primary_fib:
            if args.with_decoupler:
                dc_res = run_decoupler_activity(keep, hcop_path, progeny_top=int(cfg["decoupler"]["progeny_top"]))
                for k, df_dc in dc_res.items():
                    df_dc.to_csv(rob_dir / f"fibroblast_{k}.csv")
            non_cyc = keep[keep.obs["prog_fib_cell_cycle"] <= 0.0].copy()
            de_nc = run_de(non_cyc, "Fibroblast_noncycling", "Fibroblast", contrasts_175, de_cfg)
            de_nc.to_csv(rob_dir / "fibroblast_noncycling_DE.csv", index=False)
    if full_primary_mac is None:
        raise ValueError(f"gse175889.primary.Macrophage={primary_mac!r} is not a configured dataset")

    de_other = add_concordance(pd.concat(other_de, ignore_index=True), padj_cut=padj_cut)

    late = cfg["gse175889"]["fibroblast_6wk"]
    logger.info("=== GSE175889 %s (Fibroblast) ===", late["name"])
    adata = preprocess(load_gse175889_dataset(gse_dir, late["samples"]), cfg)
    annotate_dataset(adata, late["name"]).to_csv(out / f"annotation_{late['name']}.csv")
    counts.append(cell_counts(adata, late["name"]))
    keep_late = adata[adata.obs["cell_type"] == "Fibroblast"].copy()
    kept_adatas[late["name"]] = keep_late
    aggregate_pseudobulk(keep_late, late["name"], late["samples"], fib_pb_cols, fib_pb_meta)
    de_late = run_de(keep_late, late["name"], "Fibroblast", contrasts_175, de_cfg)
    de_late.to_csv(out / "DE_fibroblast_6wk_all_genes.csv", index=False)
    classify_timecourse(de_other[de_other["dataset"] == primary_fib], de_late, padj_cut, lfc_cut).to_csv(
        out / "fibroblast_1wk_vs_6wk.csv", index=False
    )

    # Fibroblast label audit (diagnostic only; no scenarios): early vs late fibroblast library sets.
    fib_pb_counts = pd.DataFrame(fib_pb_cols).dropna().astype(int)
    fib_conditions = tuple(cfg["gse175889"]["datasets"][primary_fib]["samples"])
    if set(late["samples"]) != set(fib_conditions):
        raise ValueError(f"{late['name']} conditions differ from {primary_fib}'s {fib_conditions}")
    fib_audit = rank_label_mappings(
        diagnose_label_alignment(
            fib_pb_counts, ref_set=primary_fib, target_sets=(late["name"],), conditions=fib_conditions
        )
    )
    tag(fib_audit, SCENARIO_INDEPENDENT).to_csv(rob_dir / "fibroblast_label_permutation_audit.csv", index=False)

    # Macrophage pseudobulk counts and the six-permutation audit are on DEPOSITED labels (the audit is the
    # evidence that motivates the scenarios and never feeds scenario code).
    pb_counts = pd.DataFrame(pb_cols).dropna().astype(int)
    pb_counts.to_csv(rob_dir / "pseudobulk_counts_macrophage_GSE175889.csv")
    pb_meta = pd.DataFrame(pb_meta)
    mac_conditions = tuple(cfg["gse175889"]["datasets"][ls.sorted_set]["samples"])
    mac_audit = rank_label_mappings(
        diagnose_label_alignment(
            pb_counts, ref_set=ls.sorted_set, target_sets=ls.cd45_sets, conditions=mac_conditions
        )
    )
    tag(mac_audit, SCENARIO_INDEPENDENT).to_csv(
        rob_dir / "gse175889_label_permutation_audit.csv", index=False
    )

    ext_frames = []
    ext_adatas: dict[str, sc.AnnData] = {}
    for study, spec in cfg["external_studies"].items():
        df_s, ad_s = process_external(study, spec, args.data, cfg, out, counts)
        ext_adatas[study] = ad_s
        if df_s is not None:
            ext_frames.append(df_s)
    rep = rob["severity_replicate"]
    de_rep, ad_rep = process_external(rep["name"], rep, args.data, cfg, out, counts)
    if "Mural" in markers:
        for study, ad_s in [*ext_adatas.items(), (rep["name"], ad_rep)]:
            mural_frames.append(mural_reassignment(ad_s, markers, seed, dataset=study))
    write_optional(mural_frames, rob_dir / "mural_reassignment.csv", SCENARIO_INDEPENDENT)

    # Per-condition summaries of the macrophage Library Sets depend on their labels: one copy per Label Scenario.
    label_sets = {ls.sorted_set, *ls.cd45_sets}
    counts_df = expand_condition_tables(pd.concat(counts, ignore_index=True), label_sets, ls, cfg)
    counts_df.to_csv(out / "cell_counts_by_type_and_condition.csv", index=False)
    totals = counts_df.groupby(["label_scenario", "dataset", "condition"])["n_cells"].transform("sum")
    props_df = counts_df.assign(
        total_cells_in_condition=totals,
        pct_of_condition=(100.0 * counts_df["n_cells"] / totals).round(2),
    )
    props_df.to_csv(out / "cell_proportions_by_condition.csv", index=False)
    expand_condition_tables(pd.concat(programs, ignore_index=True), label_sets, ls, cfg).to_csv(
        out / "program_scores_by_condition.csv", index=False
    )

    hallmark_mouse, coverage = translate_gene_sets(
        load_gmt(gmt_path), load_hcop_human_to_mouse(hcop_path, int(cfg["enrichment"]["hcop_min_evidence"]))
    )
    coverage.to_csv(out / "hallmark_mouse_coverage.csv", index=False)
    logger.info(
        "Hallmark: %d of %d human gene entries mapped to mouse via HCOP",
        coverage["n_human_mapped"].sum(),
        coverage["n_human"].sum(),
    )

    long_cols = [
        "study",
        "cell_type",
        "contrast",
        "gene",
        "log2FC",
        "p_value",
        "p_adj_BH",
        "pct_expr_group",
        "pct_expr_ref",
        "pct_diff",
        "rank_abs_log2FC",
        "n_cells_group",
        "n_cells_ref",
    ]
    prim_other = de_other[de_other["dataset"].isin(cfg["gse175889"]["primary"].values())]
    long_fixed = pd.concat(
        [prim_other.assign(study=PRIMARY_STUDY)[long_cols]] + [f[long_cols] for f in ext_frames], ignore_index=True
    )

    sev_a, sev_b = severity_axis_pair(cfg)
    sev_items = [(ax.study, ax.contrast, ax.sign) for ax in (sev_a, sev_b)]
    axis_by_ds = {axis_dataset_name(cfg, ax): ax for ax in (sev_a, sev_b)}
    deposited_full = {
        axis_dataset_name(cfg, ax): full_primary_mac if ax.study == PRIMARY_STUDY else ext_adatas[ax.study]
        for ax in (sev_a, sev_b)
    }
    _, rep_contrast, rep_sign = next(item for item in sev_items if item[0] == rep["axis_study"])
    de_2wk = next((f for f in ext_frames if (f["study"] == rep["axis_study"]).all()), None)

    def replicate_support(ct: str, ct_sev: pd.DataFrame) -> pd.DataFrame | None:
        """Severity genes in GSE227908's second, independent (4-week) pair, next to the 2-week pair."""
        d4 = de_rep[(de_rep["cell_type"] == ct) & (de_rep["contrast"] == rep_contrast)] if de_rep is not None else None
        if d4 is None or d4.empty:
            logger.warning("%s: no %s %s DE; skipping replicate check", rep["name"], ct, rep_contrast)
            return None
        rep_sources: dict[str, pd.DataFrame] = {}
        if de_2wk is not None:
            d2 = de_2wk[(de_2wk["cell_type"] == ct) & (de_2wk["contrast"] == rep_contrast)]
            if not d2.empty:
                rep_sources["GSE227908_2wk"] = d2.set_index("gene")
        rep_sources[rep["name"]] = d4.set_index("gene")
        return severity_gene_support(ct_sev, rep_sources, int(rep_sign), padj_cut, lfc_cut).assign(cell_type=ct)

    def axis_pair_stats(long: pd.DataFrame, ct: str) -> dict:
        return pair_stats(
            long,
            ct,
            (sev_a.study, sev_a.contrast),
            (sev_b.study, sev_b.contrast),
            sev_a.sign,
            sev_b.sign,
            SEVERITY_PAIR_ANALYSIS,
            padj_cut,
            lfc_cut,
            n_null_draws=int(rob["or_null_draws"]),
            null_strata=rob["or_null_strata"],
            seed=seed,
        )

    # Fibroblast severity outputs never depend on macrophage labels: computed once, tagged scenario-independent.
    sev_fib = recurrence(long_fixed, "Fibroblast", sev_items, padj_cut, lfc_cut)
    rep_fib = replicate_support("Fibroblast", sev_fib)

    # ---- Phase 2: every label-dependent analysis, once per Label Scenario (ADR-0010) ----
    acc: dict[str, list[pd.DataFrame]] = {}

    def put(key: str, df: pd.DataFrame | None) -> None:
        if df is not None:
            acc.setdefault(key, []).append(df)

    put("de", tag(de_other, NA))
    put("long", tag(long_fixed, NA))
    put("severity", tag(sev_fib, NA))
    put("replicate", tag(rep_fib, NA) if rep_fib is not None else None)
    put("pair", tag(pd.DataFrame([axis_pair_stats(long_fixed, "Fibroblast")]), NA))
    put("hallmark", tag(hallmark_enrichment(prim_other, hallmark_mouse, padj_cut, lfc_cut), NA))

    doublet_calls = {
        ds: detect_doublets(ad, rob["scrublet"], seed, dataset=ds) for ds, ad in deposited_full.items()
    }
    axis_cache: dict[tuple, dict[str, pd.DataFrame]] = {}
    primary_axis_full: dict[str, sc.AnnData] = {}
    primary_severity_dirs: dict[str, int] = {}
    ivs = cfg["implant_vs_saline"]
    for scen in ls.scenarios:
        logger.info("=== Label Scenario %s ===", scen)
        keeps = {n: scenario_view(k, n, scen, ls, cfg) for n, k in mac_keeps.items()}
        mac_de = [run_de(k, n, "Macrophage", contrasts_175, de_cfg) for n, k in keeps.items()]
        de_mac = add_concordance(pd.concat([d for d in mac_de if not d.empty], ignore_index=True), padj_cut=padj_cut)
        de_all = pd.concat([de_mac, de_other], ignore_index=True)
        put("de", tag(de_mac, scen))
        put("rho", tag(library_pair_rho(de_mac), scen))
        put(
            "rotation",
            tag(
                diagnose_contrast_rotation(
                    de_mac, ref_set=ls.sorted_set, target_sets=ls.cd45_sets, conditions=mac_conditions
                ),
                scen,
            ),
        )

        meta_s = relabel_pseudobulk_meta(pb_meta, scen, cfg)
        put("pb_meta", tag(meta_s, scen))
        pb_res = run_pseudobulk_deseq(pb_counts, meta_s, contrasts_175, int(cfg["pseudobulk"]["min_total_counts"]))
        put("pb", tag(pb_res, scen))

        prim_mac = de_mac[de_mac["dataset"] == primary_mac]
        put("hallmark", tag(hallmark_enrichment(prim_mac, hallmark_mouse, padj_cut, lfc_cut), scen))
        long_mac = prim_mac.assign(study=PRIMARY_STUDY)[long_cols]
        put("long", tag(long_mac, scen))
        long = pd.concat([long_mac, long_fixed], ignore_index=True)

        put("implant", tag(implant_vs_saline_sets(de_all, ivs["cell_type"], ivs["contrasts"], padj_cut, lfc_cut), scen))
        sev_mac = recurrence(long, "Macrophage", sev_items, padj_cut, lfc_cut)
        put("severity", tag(sev_mac, scen))

        # Do the macrophage severity genes hold beyond the primary set (CD45 sets, pseudobulk)?
        mac_axis_de = de_mac[de_mac["contrast"] == sev_a.contrast]
        sources = {name: d.set_index("gene") for name, d in mac_axis_de.groupby("dataset", sort=False)}
        sources["pseudobulk"] = (
            pb_res[pb_res["contrast"] == sev_a.contrast]
            .rename(columns={"log2FoldChange": "log2FC", "padj": "p_adj_BH"})
            .set_index("gene")
        )
        put("support", tag(severity_gene_support(sev_mac, sources, int(sev_a.sign), padj_cut, lfc_cut), scen))
        rep_mac = replicate_support("Macrophage", sev_mac)
        put("replicate", tag(rep_mac, scen) if rep_mac is not None else None)
        put("pair", tag(pd.DataFrame([axis_pair_stats(long, "Macrophage")]), scen))

        up = set(sev_mac.loc[sev_mac["n_studies_up"] == 2, "gene"])
        dn = set(sev_mac.loc[sev_mac["n_studies_down"] == 2, "gene"])
        severity_dirs = severity_directions(up, dn)
        axis_full = {
            ds: scenario_view(ad, primary_mac, scen, ls, cfg) if ds == primary_mac else ad
            for ds, ad in deposited_full.items()
        }
        if scen == ls.primary:
            primary_axis_full, primary_severity_dirs = axis_full, severity_dirs
        # Heavy axis analyses depend only on the primary set's labels and the severity genes; scenarios that share
        # both (cd45_rotated vs as_deposited) reuse one computation, tagged per scenario.
        key = (tuple(sorted(ls.condition_map(primary_mac, scen).items())), tuple(sorted(severity_dirs.items())))
        if key not in axis_cache:
            axis_cache[key] = severity_axis_robustness(
                cfg, scen, keeps[primary_mac], axis_full, axis_by_ds, severity_dirs, doublet_calls, primary_mac
            )
        for name, df in axis_cache[key].items():
            put(name, tag(df, scen))

    # Persistent fibroblast genes (scenario-independent): both time points tested at ONE shared equal-cell target
    # per contrast; a gene is retained in a repeat only when significant in its persistent direction there.
    n_rep = int(rob["downsampling_repeats"])
    logger.info("=== Equal-cell downsampling stability, fibroblasts (%d repeats) ===", n_rep)
    fib_1wk, fib_6wk = kept_adatas[primary_fib], kept_adatas[late["name"]]
    tc_df = pd.read_csv(out / "fibroblast_1wk_vs_6wk.csv")
    fib_ds_de, fib_ds_gene, fib_ds_rows = [], [], []
    for contrast_name, grp, ref in downsampling_contrasts(cfg):
        n_shared = min(equal_cell_target(fib_1wk, grp, ref), equal_cell_target(fib_6wk, grp, ref))
        per_tp = []
        for ds_name, ad_tp in ((primary_fib, fib_1wk), (late["name"], fib_6wk)):
            r, g = downsample_de_stability(
                ad_tp, ds_name, "Fibroblast", grp, ref, de_cfg, n_rep, seed, n_cells_override=n_shared
            )
            fib_ds_de.append(r)
            fib_ds_gene.append(g)
            per_tp.append(g)
        pers = tc_df[(tc_df["contrast"] == contrast_name) & (tc_df["category"] == "persistent")]
        expected = pd.Series(pers["direction"].to_numpy(dtype=int), index=pers["gene"].to_numpy())
        retention = pd.concat([directional_retention(g, expected) for g in per_tp], axis=1).min(axis=1)
        same_sign = pd.concat(
            [g.set_index("gene")["frac_same_sign"].reindex(expected.index) for g in per_tp], axis=1
        ).min(axis=1, skipna=False)
        fib_ds_rows.append(retention_row(f"fibroblast_persistent_{contrast_name}", retention, same_sign))
    for key, frames in (
        ("downsampling_de_stability", fib_ds_de),
        ("downsampling_gene_stability", fib_ds_gene),
        ("downsampling_overlap_stability", [pd.DataFrame(fib_ds_rows)]),
    ):
        acc[key] = [tag(pd.concat(frames, ignore_index=True), NA), *acc[key]]

    def write(key: str, rel: str) -> None:
        pd.concat(acc[key], ignore_index=True).to_csv(out / rel, index=False)

    write("de", "DE_all_genes_all_datasets.csv")
    write("rho", "robustness/macrophage_library_pair_rho.csv")
    write("rotation", "robustness/gse175889_contrast_rotation_audit.csv")
    write("pb_meta", "robustness/pseudobulk_meta_macrophage_GSE175889.csv")
    write("pb", "robustness/pseudobulk_macrophage_GSE175889.csv")
    write("hallmark", "pathway_enrichment_hallmark.csv")
    write("long", "meta/meta_all_contrasts_long.csv")
    write("implant", "implant_vs_saline_macrophage.csv")
    write("severity", "meta/meta_severity_axis.csv")
    write("support", "robustness/macrophage_severity_gene_support.csv")
    if "replicate" in acc:
        write("replicate", f"robustness/severity_gene_support_{rep['name']}.csv")
    write("pair", "robustness/cross_study_pair_stats.csv")
    for key, rel in AXIS_ROBUSTNESS_FILES.items():
        write(key, rel)

    # Scenario sensitivity summary: GSE227908 concordance is REPORTED per scenario, never used to choose one.
    label_scenario_summary(
        pd.concat(acc["severity"], ignore_index=True),
        pd.concat(acc["pair"], ignore_index=True),
        pd.concat(acc["implant"], ignore_index=True),
        pd.concat(acc["pb"], ignore_index=True),
        ls.scenarios,
        int(ivs["min_library_sets"]),
        pair_analysis=SEVERITY_PAIR_ANALYSIS,
    ).to_csv(rob_dir / "label_scenario_summary.csv", index=False)

    # Annotation sensitivity (primary Label Scenario only): marker-panel variants on the severity-axis datasets.
    reassign_frames, effect_frames = [], []
    for variant, overrides in rob["annotation_variants"].items():
        v_markers = variant_markers(markers, overrides)
        for ds_name, ax in axis_by_ds.items():
            logger.info("=== Annotation variant %s: %s ===", variant, ds_name)
            full = primary_axis_full[ds_name]
            v_labels = annotate_labels(full, v_markers, seed=seed)
            reassign_frames.append(
                cell_type_reassignment(
                    full.obs, full.obs["cell_type"], v_labels, "Macrophage", dataset=ds_name
                ).assign(variant=variant)
            )
            effect_frames.append(
                annotation_sensitivity_effects(
                    full,
                    v_labels,
                    "Macrophage",
                    primary_severity_dirs,
                    ax.sign,
                    contrast=(ax.group, ax.ref),
                    de_cfg=de_cfg,
                    dataset=ds_name,
                ).assign(variant=variant)
            )
    write_optional(reassign_frames, rob_dir / "annotation_reassignment.csv", ls.primary)
    write_optional(effect_frames, rob_dir / "annotation_sensitivity_per_gene.csv", ls.primary)

    finish_run_info(out, info)
    n_files = record_outputs(out, out, "results", "run_all", since)
    logger.info("Pipeline complete. %d outputs written to %s (listed in run_manifest.json)", n_files, out)


if __name__ == "__main__":
    main()
