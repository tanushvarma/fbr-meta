"""PR2 contamination sensitivity: full-library Scrublet calls and the Contaminant-Source Sensitivity Bound."""

import copy

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from fbr_meta.config import DEFAULT_CONFIG, axis_contrasts, load_config
from fbr_meta.core import (
    check_anchor_disjoint,
    contaminant_source_bound,
    contrast_effects,
    detect_doublets,
    doublet_call_column,
    run_de,
    scrublet_separation,
    tipping_fractions,
)

CFG = load_config(DEFAULT_CONFIG)
SCRUB = CFG["robustness"]["scrublet"]
DE_CFG = CFG["de"]


# --- Scrublet ----------------------------------------------------------------------------------------------


def _library(rng, gsm, cond, n_mac, n_neut, n_dbl, n_genes=400, homogeneous=False):
    """Raw-count library: macrophage-like and neutrophil-like profiles plus ``n_dbl`` planted mac+neut doublets."""
    base = np.random.default_rng(99).gamma(0.6, 1.0, n_genes)
    p_mac, p_neut = base.copy(), base.copy()
    if not homogeneous:
        p_mac[:60] *= 12
        p_neut[60:120] *= 12
    p_mac, p_neut = p_mac / p_mac.sum(), p_neut / p_neut.sum()

    def draw(p, k):
        return rng.poisson(p * rng.lognormal(np.log(2000), 0.3, k)[:, None])

    x = np.vstack([draw(p_mac, n_mac), draw(p_neut, n_neut), draw(p_mac, n_dbl) + draw(p_neut, n_dbl)])
    kind = ["Macrophage"] * n_mac + ["Neutrophil"] * n_neut + ["planted_doublet"] * n_dbl
    obs = pd.DataFrame(
        {
            "sample": gsm,
            "condition": cond,
            "kind": kind,
            "cell_type": [k.replace("planted_doublet", "Macrophage") for k in kind],
        },
        index=[f"{gsm}_{i}" for i in range(len(kind))],
    )
    return ad.AnnData(
        sparse.csr_matrix(x.astype(float)), obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(n_genes)])
    )


def _with_counts(adata):
    adata.layers["counts"] = adata.X.copy()
    return adata


@pytest.fixture(scope="module")
def doublet_run():
    rng = np.random.default_rng(0)
    full = _with_counts(
        ad.concat(
            [
                _library(rng, "L1", "Hi", 2000, 900, 60),
                _library(rng, "L2", "Lo", 1500, 0, 0, homogeneous=True),
                _library(rng, "L3", "Tiny", 20, 5, 0),
            ]
        )
    )
    return full, *detect_doublets(full, SCRUB, seed=0, dataset="toy")


def test_planted_doublets_score_higher_and_are_enriched_among_calls(doublet_run):
    _, out, summary = doublet_run
    lib = out.obs[out.obs["sample"] == "L1"]
    planted = lib["kind"] == "planted_doublet"
    assert lib.loc[planted, "doublet_score"].median() > lib.loc[~planted, "doublet_score"].quantile(0.95)
    called = lib[doublet_call_column(SCRUB["headline_multiplier"])]
    # Planted doublets are 2% of the library; among headline calls they must be heavily over-represented.
    assert planted[called].mean() > 0.5
    assert summary.loc[summary["library"] == "L1", "status"].eq("called").all()


def test_call_counts_follow_expected_rate_formula(doublet_run):
    full, out, summary = doublet_run
    n = int((full.obs["sample"] == "L1").sum())
    r = SCRUB["rate_per_1000_cells"] * n / 1000
    rows = summary[summary["library"] == "L1"].set_index("multiplier")
    assert sorted(rows.index) == sorted(float(m) for m in SCRUB["rate_multipliers"])
    for m in SCRUB["rate_multipliers"]:
        assert rows.loc[float(m), "expected_rate"] == pytest.approx(r)
        assert rows.loc[float(m), "n_called"] == round(r * m * n)
        assert int(out.obs.loc[out.obs["sample"] == "L1", doublet_call_column(m)].sum()) == round(r * m * n)
    # Calls are nested: doubling the rate keeps every lower-rate call.
    lo, hi = (out.obs[doublet_call_column(m)] for m in (min(SCRUB["rate_multipliers"]), max(SCRUB["rate_multipliers"])))
    assert not (lo & ~hi).any()


def test_homogeneous_library_is_indeterminate_with_no_calls(doublet_run):
    _, out, summary = doublet_run
    rows = summary[summary["library"] == "L2"]
    assert rows["status"].eq("indeterminate").all() and rows["n_called"].eq(0).all()
    assert out.obs.loc[out.obs["sample"] == "L2", "doublet_score"].notna().all()


def test_tiny_library_is_too_few_cells(doublet_run):
    _, out, summary = doublet_run
    rows = summary[summary["library"] == "L3"]
    assert rows["status"].eq("too_few_cells").all() and rows["n_called"].eq(0).all()
    assert out.obs.loc[out.obs["sample"] == "L3", "doublet_score"].isna().all()
    assert list(summary.columns[:8]) == [
        "dataset",
        "library",
        "condition",
        "n_cells",
        "expected_rate",
        "multiplier",
        "n_called",
        "status",
    ]


# --- Contaminant-source bound ------------------------------------------------------------------------------

ANCHORS = ["Anc1", "Anc2", "Anc3"]
PLANTED = 0.05


def _contam_dataset(seed=0, n_neut_hi=40, n_mac=300, planted=PLANTED, n_bg=300):
    """Two libraries (Hi = more fibrotic, Lo). Hi macrophages carry ``planted`` neutrophil contamination.

    ``Contam``: low in macrophages, high in neutrophils, equal across conditions -> its Hi-up effect is pure
    contamination. ``Genuine``: macrophage-expressed, truly 2x up in Hi, also high in neutrophils (S100a8-like).
    """
    rng = np.random.default_rng(seed)
    genes = [f"bg{i}" for i in range(n_bg)] + ANCHORS + ["Contam", "Genuine"]
    base = rng.gamma(0.8, 1.0, n_bg)
    mac = np.concatenate([base, [0, 0, 0], [0.2, 2.0]])
    neut = np.concatenate([base * 0.5, [8, 6, 4], [10.0, 20.0]])
    mac_hi = mac.copy()
    mac_hi[-1] *= 2.0
    prof = {k: v / v.sum() for k, v in {"mac": mac, "mac_hi": mac_hi, "neut": neut}.items()}

    def cells(p, k):
        return rng.poisson(p * rng.lognormal(np.log(3000), 0.25, k)[:, None])

    blocks = [
        (cells((1 - planted) * prof["mac_hi"] + planted * prof["neut"], n_mac), "S_hi", "Hi", "Macrophage"),
        (cells(prof["neut"], n_neut_hi), "S_hi", "Hi", "Neutrophil"),
        (cells(prof["mac"], n_mac), "S_lo", "Lo", "Macrophage"),
    ]
    x = np.vstack([b[0] for b in blocks]).astype(float)
    obs = pd.concat(
        [pd.DataFrame({"sample": s, "condition": c, "cell_type": t}, index=range(len(b))) for b, s, c, t in blocks],
        ignore_index=True,
    )
    obs.index = obs.index.astype(str)
    adata = ad.AnnData(sparse.csr_matrix(x), obs=obs, var=pd.DataFrame(index=genes))
    return _with_counts(adata)


def _cs_cfg(**over):
    cfg = copy.deepcopy(CFG["robustness"]["contaminant_source"])
    cfg["anchor_markers"] = ANCHORS
    cfg["tipping_grid"] = [round(0.01 * k, 2) for k in range(11)] + [0.15, 0.2]
    cfg["leave_cells_out"] = {"n_resamples": 3, "keep_fraction": 0.5}
    cfg.update(over)
    return cfg


SEV = {"Contam": 1, "Genuine": 1}


@pytest.fixture(scope="module")
def bound_run():
    adata = _contam_dataset()
    per_gene, frac = contaminant_source_bound(
        adata, "Macrophage", _cs_cfg(), SEV, 1, contrast=("Hi", "Lo"), de_cfg=DE_CFG, dataset="toy", seed=0
    )
    return adata, per_gene, frac


def test_anchor_estimate_recovers_planted_fraction_and_source_status(bound_run):
    _, _, frac = bound_run
    prim = frac[frac["variant"] == "primary"].set_index("condition")
    assert prim.loc["Hi", "estimated_fraction"] == pytest.approx(PLANTED, abs=0.01)
    assert prim.loc["Lo", "estimated_fraction"] == pytest.approx(0.0, abs=0.005)
    assert prim.loc["Hi", "source_status"] == "own_library"
    assert prim.loc["Lo", "source_status"] == "borrowed" and prim.loc["Lo", "source_libraries"] == "S_hi"
    variants = set(frac["variant"])
    assert {f"loo_anchor:{a}" for a in ANCHORS} <= variants
    assert {f"half_cells:{k}" for k in range(3)} <= variants
    loo = frac[frac["variant"].str.startswith("loo_anchor") & (frac["condition"] == "Hi")]
    assert loo["estimated_fraction"].between(PLANTED - 0.02, PLANTED + 0.02).all()


def test_planted_gene_tipping_fraction_brackets_planted_level(bound_run):
    _, per_gene, _ = bound_run
    tip = tipping_fractions(per_gene).set_index(["variant", "gene", "mode"])["tipping_fraction"]
    t = tip.loc[("primary", "Contam", "more_fibrotic_only")]
    assert PLANTED - 0.02 <= t <= PLANTED + 0.03
    base = per_gene[(per_gene["variant"] == "primary") & (per_gene["fraction"] == 0.0) & (per_gene["gene"] == "Contam")]
    assert base["direction_kept"].all() and (base["log2FC"] > 0).all()


def test_genuinely_expressed_gene_does_not_flip_at_small_fractions(bound_run):
    _, per_gene, _ = bound_run
    tip = tipping_fractions(per_gene)
    genuine = tip[(tip["gene"] == "Genuine")]
    # Overcorrection guard: subtracting up to twice the planted contamination must not reverse a real effect.
    assert (genuine["tipping_fraction"].isna() | (genuine["tipping_fraction"] > 2 * PLANTED)).all()


def test_bound_matches_run_de_at_zero_fraction_and_has_spec_columns(bound_run):
    adata, per_gene, _ = bound_run
    mac = adata[adata.obs["cell_type"] == "Macrophage"].copy()
    import scanpy as sc

    sc.pp.normalize_total(mac, target_sum=1e4)
    sc.pp.log1p(mac)
    de = run_de(mac, "toy", "Macrophage", [("Hi", "Lo")], DE_CFG).set_index("gene")
    zero = per_gene[(per_gene["variant"] == "primary") & (per_gene["fraction"] == 0.0)].set_index(["mode", "gene"])
    for mode in ("symmetric", "more_fibrotic_only"):
        for g in SEV:
            assert zero.loc[(mode, g), "log2FC"] == pytest.approx(de.loc[g, "log2FC"])
            assert zero.loc[(mode, g), "detection_change"] == pytest.approx(0.0)
    for col in (
        "dataset",
        "gene",
        "mode",
        "fraction",
        "log2FC",
        "direction_kept",
        "detection_change",
        "sig_descriptive",
        "variant",
    ):
        assert col in per_gene.columns
    prim = per_gene[per_gene["variant"] == "primary"]
    # NA only where run_de's detection filter drops the gene (both conditions below min_pct_expr).
    untested = prim["sig_descriptive"].isna()
    assert (prim.loc[untested, ["pct_expr_group", "pct_expr_ref"]] < DE_CFG["min_pct_expr"]).all(axis=None)
    assert prim.loc[prim["fraction"] == 0.0, "sig_descriptive"].notna().all()
    assert per_gene.loc[per_gene["variant"] != "primary", "sig_descriptive"].isna().all()
    assert set(tipping_fractions(per_gene).columns) >= {"dataset", "gene", "mode", "tipping_fraction"}


def test_no_source_cells_marks_libraries_unavailable_and_emits_no_gene_rows():
    adata = _contam_dataset(n_neut_hi=0)
    per_gene, frac = contaminant_source_bound(
        adata, "Macrophage", _cs_cfg(), SEV, 1, contrast=("Hi", "Lo"), de_cfg=DE_CFG, dataset="toy", seed=0
    )
    assert frac["source_status"].eq("unavailable").all() and frac["estimated_fraction"].isna().all()
    assert per_gene.empty


def test_too_few_own_source_cells_are_borrowed_from_pool():
    adata = _contam_dataset(n_neut_hi=10)
    _, frac = contaminant_source_bound(
        adata,
        "Macrophage",
        _cs_cfg(min_source_cells=5),
        SEV,
        1,
        contrast=("Hi", "Lo"),
        de_cfg=DE_CFG,
        dataset="toy",
        seed=0,
    )
    prim = frac[frac["variant"] == "primary"].set_index("condition")["source_status"]
    assert prim.to_dict() == {"Hi": "own_library", "Lo": "borrowed"}
    _, frac = contaminant_source_bound(
        adata,
        "Macrophage",
        _cs_cfg(min_source_cells=11),
        SEV,
        1,
        contrast=("Hi", "Lo"),
        de_cfg=DE_CFG,
        dataset="toy",
        seed=0,
    )
    assert frac["source_status"].eq("unavailable").all()


def test_anchor_markers_must_be_disjoint_from_severity_genes():
    with pytest.raises(ValueError, match="Anc1"):
        contaminant_source_bound(
            _contam_dataset(),
            "Macrophage",
            _cs_cfg(),
            {"Anc1": 1, "Contam": 1},
            1,
            contrast=("Hi", "Lo"),
            de_cfg=DE_CFG,
            dataset="toy",
            seed=0,
        )
    with pytest.raises(ValueError):
        check_anchor_disjoint(["Retnlg", "S100a8"], ["S100a8", "Il1b"])


def test_config_anchor_markers_avoid_severity_and_macrophage_genes():
    anchors = set(CFG["robustness"]["contaminant_source"]["anchor_markers"])
    program_genes = {g for genes in CFG["programs"].values() for g in genes}
    assert not anchors & program_genes
    assert not anchors & {"Lcn2", "Chil3", "S100a8", "S100a9"}
    assert "ambient_rho" not in CFG["robustness"]
    assert len(axis_contrasts(CFG, "severity")) == 2


def test_headline_rows_and_headline_must_be_a_multiplier(doublet_run):
    _, _, summary = doublet_run
    assert set(summary.loc[summary["headline"], "multiplier"]) == {float(SCRUB["headline_multiplier"])}
    bad = {**SCRUB, "headline_multiplier": 3.0}
    with pytest.raises(ValueError, match="headline_multiplier"):
        detect_doublets(doublet_run[0], bad, seed=0, dataset="toy")


def test_run_all_doublet_removal_effects_per_gene(doublet_run):
    import importlib.util
    from pathlib import Path

    spec = importlib.util.spec_from_file_location(
        "run_all", Path(__file__).resolve().parents[1] / "scripts" / "run_all.py"
    )
    run_all = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(run_all)
    import scanpy as sc

    _, out, _ = doublet_run
    # Keep the off-contrast "Tiny" library and plant calls in it: they must not count as removed for Hi vs Lo.
    mac = out[out.obs["cell_type"] == "Macrophage"].copy()
    off = (mac.obs["condition"] == "Tiny").to_numpy()
    assert off.sum() > 0
    for m in SCRUB["rate_multipliers"]:
        col = doublet_call_column(m)
        mac.obs[col] = mac.obs[col].to_numpy() | off
    sc.pp.normalize_total(mac, target_sum=1e4)
    sc.pp.log1p(mac)
    ax = axis_contrasts({"cross_study_axes": {"severity": [["toy", "Hi_vs_Lo", 1]]}})[0]
    res = run_all.doublet_removal_effects(mac, "toy", ax, {"g0": 1, "g70": -1}, SCRUB["rate_multipliers"], DE_CFG)
    assert sorted(res["multiplier"].unique()) == [0.0, *sorted(float(m) for m in SCRUB["rate_multipliers"])]
    removed = res.groupby("multiplier")[["n_removed", "n_removed_group", "n_removed_ref"]].first()
    assert (removed.loc[0.0] == 0).all()
    cond = mac.obs["condition"]
    for m in SCRUB["rate_multipliers"]:
        calls = mac.obs[doublet_call_column(m)]
        n_hi, n_lo = int((calls & (cond == "Hi")).sum()), int((calls & (cond == "Lo")).sum())
        assert removed.loc[float(m), "n_removed_group"] == n_hi
        assert removed.loc[float(m), "n_removed_ref"] == n_lo
        assert removed.loc[float(m), "n_removed"] == n_hi + n_lo < int(calls.sum())
    assert res.loc[res["multiplier"] == 0.0, "detection_change"].eq(0).all()


def _load_script(name):
    import importlib.util
    from pathlib import Path

    spec = importlib.util.spec_from_file_location(name, Path(__file__).resolve().parents[1] / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# --- Second-round review guards ----------------------------------------------------------------------------


def test_empty_contrast_arm_skips_bound_with_status_row():
    adata = _contam_dataset()
    adata = adata[~((adata.obs["condition"] == "Lo") & (adata.obs["cell_type"] == "Macrophage"))].copy()
    per_gene, frac = contaminant_source_bound(
        adata, "Macrophage", _cs_cfg(), SEV, 1, contrast=("Hi", "Lo"), de_cfg=DE_CFG, dataset="toy", seed=0
    )
    assert per_gene.empty
    assert not frac.empty and frac["contrast_status"].eq("empty_contrast_arm").all()


def test_contrast_status_ok_on_normal_run(bound_run):
    _, _, frac = bound_run
    assert frac["contrast_status"].eq("ok").all()


def test_half_cells_rows_report_contributing_source_libraries():
    adata = _contam_dataset(n_neut_hi=10)
    neut = np.flatnonzero((adata.obs["cell_type"] == "Neutrophil").to_numpy())
    adata.obs["sample"] = adata.obs["sample"].astype(str)
    adata.obs.iloc[neut[0], adata.obs.columns.get_loc("sample")] = "S_x"  # a second source library, one cell
    cfg = _cs_cfg(min_source_cells=10, leave_cells_out={"n_resamples": 8, "keep_fraction": 0.5})
    _, frac = contaminant_source_bound(
        adata, "Macrophage", cfg, SEV, 1, contrast=("Hi", "Lo"), de_cfg=DE_CFG, dataset="toy", seed=0
    )
    prim = frac[(frac["variant"] == "primary") & (frac["library"] == "S_lo")]
    assert prim["source_libraries"].item() == "S_hi;S_x"
    half = frac[frac["variant"].str.startswith("half_cells") & (frac["library"] == "S_lo")]
    libs = half["source_libraries"].str.split(";").map(set)
    assert libs.map(lambda s: s <= {"S_hi", "S_x"} and "S_hi" in s).all()
    assert (~libs.map(lambda s: "S_x" in s)).any(), "a resample without the one-cell library must not list it"


def test_doublet_effects_keep_signed_effect_below_detection_cutoff(doublet_run):
    import scanpy as sc

    run_all = _load_script("run_all")
    _, out, _ = doublet_run
    mac = out[(out.obs["cell_type"] == "Macrophage") & out.obs["sample"].isin(["L1", "L2"])].copy()
    # "rare": detected in a handful of Hi cells only, far below min_pct_expr, so run_de filters it out.
    hi = np.flatnonzero((mac.obs["condition"] == "Hi").to_numpy())[:5]
    rare = np.zeros((mac.n_obs, 1))
    rare[hi, 0] = 5.0
    mac = ad.concat([mac, ad.AnnData(sparse.csr_matrix(rare), obs=mac.obs, var=pd.DataFrame(index=["rare"]))], axis=1)
    mac.obs = out.obs.loc[mac.obs_names]
    mac.layers["counts"] = mac.X.copy()
    sc.pp.normalize_total(mac, target_sum=1e4)
    sc.pp.log1p(mac)
    assert "rare" not in set(run_de(mac, "toy", "Macrophage", [("Hi", "Lo")], DE_CFG)["gene"])
    ax = axis_contrasts({"cross_study_axes": {"severity": [["toy", "Hi_vs_Lo", 1]]}})[0]
    res = run_all.doublet_removal_effects(mac, "toy", ax, {"rare": 1}, SCRUB["rate_multipliers"], DE_CFG)
    assert res["log2FC"].gt(0).all() and res["direction_kept"].eq(True).all()
    assert res["sig_descriptive"].isna().all()


def test_contrast_effects_nan_when_an_arm_is_empty():
    a = ad.AnnData(
        sparse.csr_matrix(np.ones((4, 2))),
        obs=pd.DataFrame({"condition": ["Hi"] * 4}, index=list("abcd")),
        var=pd.DataFrame(index=["x", "y"]),
    )
    assert contrast_effects(a, "Hi", "Lo", ["x", "y"], 0.1).isna().all().all()


def test_scrublet_survives_small_gene_poor_libraries():
    cfg = {**SCRUB, "min_cells": 30, "n_prin_comps": 30}
    rng = np.random.default_rng(0)
    for n, g in [(100, 60), (31, 20), (100, 4)]:
        x = rng.poisson(rng.gamma(0.6, 1, g) * 3, (n, g)).astype(float)
        obs = pd.DataFrame({"sample": "L", "condition": "c", "cell_type": "M"}, index=[f"c{i}" for i in range(n)])
        a = _with_counts(ad.AnnData(sparse.csr_matrix(x), obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(g)])))
        _, summary = detect_doublets(a, cfg, seed=0, dataset="toy")
        assert summary["status"].isin(["called", "indeterminate"]).all()
        assert (summary["n_unscored"] <= n).all()


def test_scrublet_separation_ignores_nan_scores():
    obs = np.linspace(0, 1, 100)
    sim = np.full(50, 2.0)
    clean = scrublet_separation(obs, sim, 0.9)
    assert scrublet_separation(np.append(obs, np.nan), sim, 0.9) == pytest.approx(clean)
    assert np.isnan(scrublet_separation(np.full(5, np.nan), sim, 0.9))


def test_qc_ledger_keys_include_library(tmp_path):
    cn = _load_script("collect_numbers")
    rob = tmp_path / "robustness"
    rob.mkdir()
    pd.DataFrame(
        {
            "dataset": "toy", "library": ["GSM1", "GSM2"], "condition": "PCL", "n_cells": 100,
            "expected_rate": 0.0008, "multiplier": 1.0, "n_called": [1, 2], "status": "called", "headline": True,
            "separation_excess": 0.3, "n_unscored": 0,
        }
    ).to_csv(rob / "doublet_summary.csv", index=False)
    pd.DataFrame(
        {
            "dataset": "toy", "library": ["GSM1", "GSM2"], "condition": "PCL", "variant": "primary",
            "source_status": "own_library", "estimated_fraction": [0.01, 0.02],
        }
    ).to_csv(rob / "contaminant_source_fraction.csv", index=False)
    n = cn.Numbers(tmp_path)
    cn.qc_and_downsampling(n)
    keys = [r["key"] for r in n.rows]
    assert len(keys) == len(set(keys)) == 4
    assert "qc.doublets.toy.PCL.GSM1.n_called" in keys
    assert "qc.contaminant_source.toy.PCL.GSM2.estimated_fraction" in keys
