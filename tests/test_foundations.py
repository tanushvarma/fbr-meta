"""PR1 foundations: Haldane OR, stratified null, direction-aware downsampling, loaders, config-driven contrasts."""

import copy
import gzip
import importlib.util
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from fbr_meta.config import DEFAULT_CONFIG, axis_contrasts, downsampling_contrasts, load_config
from fbr_meta.core import directional_retention, downsample_de_stability, equal_cell_target
from fbr_meta.loaders import load_dense_txt, load_gse175889_sample
from fbr_meta.stats import _or_ci95, haldane_or, pair_stats

RUN_ALL = Path(__file__).resolve().parents[1] / "scripts" / "run_all.py"
STRATA = {"max_bins": 10, "min_genes_per_bin": 50}


# --- Haldane OR / Woolf CI ---------------------------------------------------------------------------------


def _hand_or_ci(a, b, c, d):
    a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    log_or = np.log(a * d / (b * c))
    se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return np.exp(log_or), np.exp(log_or - 1.96 * se), np.exp(log_or + 1.96 * se)


@pytest.mark.parametrize(
    "cells",
    [(0, 5, 7, 100), (8, 0, 7, 100), (8, 5, 0, 100), (8, 5, 7, 0), (8, 5, 7, 100), (0, 0, 0, 0)],
)
def test_haldane_or_and_ci_match_hand_computation_for_each_zero_cell(cells):
    or_hand, lo_hand, hi_hand = _hand_or_ci(*cells)
    assert haldane_or(*cells) == pytest.approx(or_hand)
    lo, hi = _or_ci95(*cells)
    assert (lo, hi) == (round(lo_hand, 2), round(hi_hand, 2))
    assert np.isfinite(lo) and np.isfinite(hi) and lo <= haldane_or(*cells) <= hi


def test_haldane_is_applied_even_without_zero_cells():
    # Old code only added 0.5 when a cell was zero; now it always does, so the OR is not the raw a*d/(b*c).
    assert haldane_or(10, 5, 5, 180) != pytest.approx(10 * 180 / 25)
    assert haldane_or(10, 5, 5, 180) == pytest.approx(10.5 * 180.5 / (5.5 * 5.5))


# --- Stratified null ---------------------------------------------------------------------------------------


def _long_from_sets(sig_a, sig_b, det, lfc=2.0):
    """Long DE table where genes in ``sig_a``/``sig_b`` are significant and up; ``det`` = detection rate per gene."""
    n = len(det)
    genes = [f"G{i}" for i in range(n)]
    frames = []
    for study, contrast, sig in (("S1", "X_vs_Y", sig_a), ("S2", "P_vs_Q", sig_b)):
        frames.append(
            pd.DataFrame(
                {
                    "study": study,
                    "cell_type": "Macrophage",
                    "contrast": contrast,
                    "gene": genes,
                    "log2FC": np.where(sig, lfc, 0.01),
                    "p_adj_BH": np.where(sig, 1e-6, 0.9),
                    "pct_expr_group": det,
                    "pct_expr_ref": det,
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def _run_pair(long, seed=0, n_draws=300, strata=STRATA):
    return pair_stats(
        long,
        "Macrophage",
        ("S1", "X_vs_Y"),
        ("S2", "P_vs_Q"),
        1,
        1,
        "t",
        0.05,
        0.5,
        n_null_draws=n_draws,
        null_strata=strata,
        seed=seed,
    )


def test_stratified_null_planted_overlap_gives_low_empirical_p():
    rng = np.random.default_rng(1)
    n = 2000
    det = rng.uniform(0.05, 0.9, n)
    a = np.zeros(n, bool)
    b = np.zeros(n, bool)
    a[:100] = True
    b[40:160] = True  # 60 shared genes, far above the ~6 expected by chance
    row = _run_pair(_long_from_sets(a, b, det))
    assert row["n_up_both"] == 60
    assert row["null_stratified"] is True
    assert row["null_or_up_emp_p"] == pytest.approx(1 / 301, abs=1e-4)
    assert row["or_haldane_up"] > 10 * row["null_or_up_p95"]


def test_stratified_null_independent_sets_median_or_near_one():
    rng = np.random.default_rng(2)
    n = 3000
    det = rng.uniform(0.05, 0.9, n)
    a = rng.random(n) < 0.08
    b = rng.random(n) < 0.08
    row = _run_pair(_long_from_sets(a, b, det))
    assert 0.6 < row["null_or_up_median"] < 1.6
    assert row["null_or_up_emp_p"] > 0.05


def test_stratified_null_absorbs_shared_detection_bias():
    # A and B are independent draws, but both only from high-detection genes: the raw OR is large, yet
    # the detection-matched null reproduces it, so the empirical p is not small.
    rng = np.random.default_rng(3)
    n = 2000
    det = rng.uniform(0.0, 1.0, n)
    high = det > np.quantile(det, 0.9)
    a = high & (rng.random(n) < 0.5)
    b = high & (rng.random(n) < 0.5)
    row = _run_pair(_long_from_sets(a, b, det))
    assert row["or_haldane_up"] > 3
    assert row["null_or_up_median"] > 3
    assert row["null_or_up_emp_p"] > 0.05


def test_stratified_null_is_seed_deterministic():
    rng = np.random.default_rng(4)
    n = 1000
    det = rng.uniform(0.05, 0.9, n)
    long = _long_from_sets(rng.random(n) < 0.1, rng.random(n) < 0.1, det)
    assert _run_pair(long, seed=7) == _run_pair(long, seed=7)


def test_constant_detection_falls_back_to_one_stratum():
    from fbr_meta.stats import detection_strata

    assert detection_strata(np.full(500, 0.3), 10, 50).tolist() == [0] * 500
    rng = np.random.default_rng(6)
    n = 1000
    a = np.zeros(n, bool)
    b = np.zeros(n, bool)
    a[:60] = True
    b[20:80] = True  # 40 shared
    row = _run_pair(_long_from_sets(a, b, np.full(n, 0.3)))
    assert row["null_n_strata"] == 1
    assert row["null_stratified"] is False  # one stratum is not a stratified null
    assert np.isfinite(row["null_or_up_median"])  # candidates found, null actually drawn
    assert row["null_or_up_emp_p"] < 0.05
    varied = _run_pair(_long_from_sets(a, b, rng.uniform(0.05, 0.9, n)))
    assert varied["null_n_strata"] == 10 and varied["null_stratified"] is True


def test_null_requires_pct_expr_columns():
    rng = np.random.default_rng(5)
    n = 200
    long = _long_from_sets(rng.random(n) < 0.1, rng.random(n) < 0.1, np.full(n, 0.3))
    no_pct = long.drop(columns=["pct_expr_ref"])
    with pytest.raises(ValueError, match="pct_expr_ref"):
        _run_pair(no_pct)
    row = _run_pair(no_pct, n_draws=0)  # no null requested: fine, and recorded as unstratified
    assert row["null_stratified"] is False
    assert np.isnan(row["null_or_up_median"])


# --- Downsampling ------------------------------------------------------------------------------------------

DE_CFG = {"min_cells_per_group": 20, "min_pct_expr": 0.1, "padj_cut": 0.05, "lfc_cut": 0.5, "pseudocount_cp10k": 1.0}


def _toy_adata(n_a, n_b, seed=0):
    """log1p(CP10K) AnnData: ``Up`` is higher in A, ``Down`` higher in B, ``G*`` are background noise."""
    import anndata as ad

    rng = np.random.default_rng(seed)
    n_bg = 20
    genes = ["Up", "Down"] + [f"G{i}" for i in range(n_bg)]
    rows = []
    for cond, n in (("A", n_a), ("B", n_b)):
        lam = np.full(len(genes), 5.0)
        lam[0] = 40.0 if cond == "A" else 2.0
        lam[1] = 2.0 if cond == "A" else 40.0
        rows.append(rng.poisson(lam, size=(n, len(genes))))
    counts = np.vstack(rows).astype(np.float32)
    x = np.log1p(counts / counts.sum(axis=1, keepdims=True) * 1e4)
    adata = ad.AnnData(X=sparse.csr_matrix(x))
    adata.var_names = genes
    adata.obs_names = [f"c{i}" for i in range(adata.n_obs)]
    adata.obs["condition"] = pd.Categorical(["A"] * n_a + ["B"] * n_b, categories=["A", "B"])
    return adata


def test_downsampling_frequencies_are_direction_aware():
    adata = _toy_adata(120, 80)
    reps, genes = downsample_de_stability(adata, "toy", "Macrophage", "A", "B", DE_CFG, n_repeats=5, seed=0)
    assert (reps["n_per_group"] == 80).all()
    g = genes.set_index("gene")
    assert g.loc["Up", "freq_sig_up"] == 1.0 and g.loc["Up", "freq_sig_down"] == 0.0
    assert g.loc["Down", "freq_sig_down"] == 1.0 and g.loc["Down", "freq_sig_up"] == 0.0
    assert g.loc["Up", "full_log2FC"] > 0 and g.loc["Up", "median_log2FC"] > 0
    assert g.loc["Down", "median_log2FC"] < 0
    assert g.loc[["Up", "Down"], "frac_same_sign"].eq(1.0).all()
    assert g.loc[["Up", "Down"], "n_repeats_tested"].eq(5).all()
    # Retention counts only significance in the EXPECTED direction.
    expected = pd.Series({"Up": 1, "Down": 1, "Missing": -1})
    ret = directional_retention(genes, expected)
    assert ret.to_dict() == {"Up": 1.0, "Down": 0.0, "Missing": 0.0}


def test_downsampling_shared_target_is_honoured():
    early, late = _toy_adata(150, 90, seed=1), _toy_adata(60, 200, seed=2)
    shared = min(equal_cell_target(early, "A", "B"), equal_cell_target(late, "A", "B"))
    assert shared == 60
    r1, _ = downsample_de_stability(early, "e", "Fibroblast", "A", "B", DE_CFG, 3, 0, n_cells_override=shared)
    r2, _ = downsample_de_stability(late, "l", "Fibroblast", "A", "B", DE_CFG, 3, 0, n_cells_override=shared)
    assert set(r1["n_per_group"]) == set(r2["n_per_group"]) == {60}
    with pytest.raises(ValueError, match="exceeds"):
        downsample_de_stability(late, "l", "Fibroblast", "A", "B", DE_CFG, 1, 0, n_cells_override=61)


def test_downsampling_empty_de_repeat_counts_as_zero():
    adata = _toy_adata(60, 60)
    # 10 cells per group is below min_cells_per_group (20), so every repeat's DE is empty.
    reps, genes = downsample_de_stability(adata, "toy", "Macrophage", "A", "B", DE_CFG, 3, 0, n_cells_override=10)
    assert len(reps) == 3
    assert (reps[["n_DE", "n_up", "n_down"]] == 0).all().all()
    g = genes.set_index("gene")
    assert (g["freq_sig_up"] == 0).all() and (g["freq_sig_down"] == 0).all()
    assert (g["frac_same_sign"] == 0).all() and (g["n_repeats_tested"] == 0).all()
    assert g["median_log2FC"].isna().all()


# --- Loaders -----------------------------------------------------------------------------------------------


def test_load_gse175889_sample_sums_duplicate_symbols(tmp_path):
    df = pd.DataFrame({"AAAC": [1, 2, 3, 4], "AAAG": [0, 5, 0, 1]}, index=pd.Index(["Gene1", "Dup", "Gene2", "Dup"]))
    with gzip.open(tmp_path / "GSM1_test.csv.gz", "wt") as fh:
        df.to_csv(fh)
    adata = load_gse175889_sample(tmp_path, "GSM1", "PCL")
    assert list(adata.var_names) == ["Gene1", "Dup", "Gene2"]
    x = adata.to_df()
    assert x.loc["GSM1:AAAC"].tolist() == [1, 6, 3]
    assert x.loc["GSM1:AAAG"].tolist() == [0, 6, 0]


def test_load_dense_txt_sums_duplicate_symbols(tmp_path):
    counts = pd.DataFrame(
        {"c1": [1, 2, 3, 4], "c2": [0, 5, 0, 1], "c3": [9, 9, 9, 9]}, index=pd.Index(["Dup", "Gene1", "Dup", "Gene2"])
    )
    counts.to_csv(tmp_path / "counts.txt.gz", sep="\t")
    meta = pd.DataFrame(
        {"Sample": ["S1", "S2", "Other"], "Initial_clustering": ["Mac", "Fib", "Mac"]}, index=["c1", "c2", "c3"]
    )
    meta.to_csv(tmp_path / "meta.txt.gz", sep="\t")
    spec = {"counts": "counts.txt.gz", "meta": "meta.txt.gz", "conditions": {"S1": "Ctrl", "S2": "Imp"}}
    adata = load_dense_txt(tmp_path, spec)
    assert list(adata.var_names) == ["Dup", "Gene1", "Gene2"]
    assert list(adata.obs_names) == ["c1", "c2"]
    x = adata.to_df()
    assert x.loc["c1"].tolist() == [4, 2, 4]
    assert x.loc["c2"].tolist() == [0, 5, 1]
    assert adata.obs["condition"].tolist() == ["Ctrl", "Imp"]


# --- Config-driven contrasts -------------------------------------------------------------------------------


def _load_run_all():
    spec = importlib.util.spec_from_file_location("run_all", RUN_ALL)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_run_all_severity_contrasts_come_from_cross_study_axes():
    run_all = _load_run_all()
    cfg = load_config(DEFAULT_CONFIG)
    a, b = run_all.severity_axis_pair(cfg)
    assert [[x.study, x.contrast, x.sign] for x in (a, b)] == cfg["cross_study_axes"]["severity"]
    assert (a.group, a.ref, b.group, b.ref) == ("ECM", "PCL", "MechStim", "Standard")
    assert run_all.axis_dataset_name(cfg, a) == cfg["gse175889"]["primary"]["Macrophage"]
    assert run_all.axis_dataset_name(cfg, b) == b.study

    # Editing the config must change what run_all resolves (no hard-coded copy).
    alt = copy.deepcopy(cfg)
    alt["cross_study_axes"]["severity"] = [["GSE175889", "PCL_vs_ECM", 1], ["GSE227908", "Standard_vs_MechStim", -1]]
    a2, b2 = run_all.severity_axis_pair(alt)
    assert (a2.group, a2.ref, a2.sign, b2.group, b2.ref, b2.sign) == ("PCL", "ECM", 1, "Standard", "MechStim", -1)


def test_run_all_has_no_hard_coded_contrasts_or_get_fallbacks():
    src = RUN_ALL.read_text()
    cfg = load_config(DEFAULT_CONFIG)
    conditions = {c for pair in cfg["gse175889"]["contrasts"] for c in pair} | {"MechStim", "Standard"}
    for ax in axis_contrasts(cfg):
        assert ax.contrast not in src
    for name, _, _ in downsampling_contrasts(cfg):
        assert name not in src
    for cond in conditions:
        assert not re.search(rf"[\"']{cond}[\"']", src), f"hard-coded condition {cond!r} in run_all.py"
    assert ".get(" not in src


def test_severity_axis_pair_requires_one_primary_and_one_external_entry():
    run_all = _load_run_all()
    cfg = load_config(DEFAULT_CONFIG)
    bad_axes = [
        [["GSE175889", "ECM_vs_PCL", -1], ["GSE175889", "PCL_vs_Saline", 1]],  # two primary-study entries
        [["GSE227908", "MechStim_vs_Standard", 1], ["GSE203099", "X_vs_Y", 1]],  # no primary-study entry
        [["GSE227908", "MechStim_vs_Standard", 1], ["GSE175889", "ECM_vs_PCL", -1]],  # primary not first
        [["GSE175889", "ECM_vs_PCL", -1]],
    ]
    for axes in bad_axes:
        alt = copy.deepcopy(cfg)
        alt["cross_study_axes"]["severity"] = axes
        with pytest.raises(ValueError, match="exactly one"):
            run_all.severity_axis_pair(alt)


@pytest.mark.parametrize("sign", [-1.5, 1.5, 0.5, 0, 2, True, "1"])
def test_axis_sign_must_be_exactly_plus_or_minus_one(sign):
    cfg = load_config(DEFAULT_CONFIG)
    alt = copy.deepcopy(cfg)
    alt["cross_study_axes"]["severity"][0][2] = sign
    with pytest.raises(ValueError, match="must be \\+1 or -1"):
        axis_contrasts(alt)


def test_axis_sign_accepts_integral_floats():
    cfg = copy.deepcopy(load_config(DEFAULT_CONFIG))
    cfg["cross_study_axes"]["severity"][0][2] = -1.0
    assert axis_contrasts(cfg)[0].sign == -1


def test_downsampling_contrasts_are_validated():
    cfg = load_config(DEFAULT_CONFIG)
    assert downsampling_contrasts(cfg) == [
        (d["name"], d["group"], d["ref"]) for d in cfg["robustness"]["downsampling_contrasts"]
    ]
    bad = copy.deepcopy(cfg)
    bad["robustness"]["downsampling_contrasts"] = [{"name": "PCL_vs_Saline", "group": "ECM", "ref": "Saline"}]
    with pytest.raises(ValueError, match="does not match"):
        downsampling_contrasts(bad)


def test_pr1_config_keys_present():
    cfg = load_config(DEFAULT_CONFIG)
    assert isinstance(cfg["pseudobulk"]["min_total_counts"], int)
    assert isinstance(cfg["enrichment"]["hcop_min_evidence"], int)
    assert isinstance(cfg["decoupler"]["progeny_top"], int)
    assert set(cfg["robustness"]["or_null_strata"]) == {"max_bins", "min_genes_per_bin"}
