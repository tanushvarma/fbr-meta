import numpy as np
import pandas as pd
import pytest
from scipy.stats import false_discovery_control

from fbr_meta.core import add_concordance, benjamini_hochberg
from fbr_meta.loaders import resolve_10x_prefix
from fbr_meta.stats import (
    collapse_duplicate_edges,
    diagnose_label_alignment,
    implant_vs_saline_sets,
    pair_stats,
    recurrence,
    severity_gene_support,
)


def test_resolve_10x_prefix_accepts_bare_gsm_or_full_prefix():
    names = [
        "GSM7110608_C_matrix.mtx.gz",
        "GSM7110608_C_barcodes.tsv.gz",
        "GSM7110609_C4_matrix.mtx.gz",
        "GSM71106090_X_matrix.mtx.gz",  # different accession sharing a prefix
    ]
    assert resolve_10x_prefix(names, "GSM7110608_C") == "GSM7110608_C"
    assert resolve_10x_prefix(names, "GSM7110609") == "GSM7110609_C4"
    with pytest.raises(FileNotFoundError):
        resolve_10x_prefix(names, "GSM7110611")


def test_implant_vs_saline_sets_needs_both_contrasts_per_set():
    rows = []
    for ds, (pcl, ecm) in {
        "Macrophage_sorted": (2.0, 1.5),  # up in both
        "CD45_young": (1.0, 0.9),  # up in both
        "CD45_old": (1.2, 0.1),  # ECM below lfc cut -> this set does not count
    }.items():
        rows += [
            (ds, "Macrophage", "PCL_vs_Saline", "Spp1", pcl, 1e-6),
            (ds, "Macrophage", "ECM_vs_Saline", "Spp1", ecm, 1e-6),
            (ds, "Macrophage", "ECM_vs_PCL", "Spp1", 5.0, 1e-9),  # ignored contrast
        ]
    rows += [("Macrophage_sorted", "Macrophage", "PCL_vs_Saline", "OneSet", -2.0, 1e-6)]
    rows += [("Macrophage_sorted", "Macrophage", "ECM_vs_Saline", "OneSet", -2.0, 1e-6)]
    de = pd.DataFrame(rows, columns=["dataset", "cell_type", "contrast", "gene", "log2FC", "p_adj_BH"])
    out = implant_vs_saline_sets(de, "Macrophage", ["PCL_vs_Saline", "ECM_vs_Saline"]).set_index("gene")
    assert out.loc["Spp1", ["n_sets_tested", "n_sets_up", "n_sets_down"]].tolist() == [3, 2, 0]
    assert out.loc["OneSet", ["n_sets_tested", "n_sets_up", "n_sets_down"]].tolist() == [1, 0, 1]
    assert "CD45_old:ECM_vs_Saline" in out.columns
    assert list(out.index) == ["Spp1", "OneSet"]


def test_severity_gene_support_checks_direction_and_significance():
    severity = pd.DataFrame(
        {"gene": ["Spp1", "Il1b", "Retnla", "Other"], "n_studies_up": [2, 2, 0, 1], "n_studies_down": [0, 0, 2, 0]}
    )
    # ECM_vs_PCL is flipped (sign -1): severity-up genes should have negative log2FC (higher in PCL).
    cd45 = pd.DataFrame(
        {"log2FC": [-1.2, 0.3, 0.9], "p_adj_BH": [1e-4, 0.01, 0.2]}, index=pd.Index(["Spp1", "Il1b", "Retnla"])
    )
    out = severity_gene_support(severity, {"CD45_young": cd45, "empty": cd45.iloc[:0]}, sign=-1).set_index("gene")
    assert list(out.index) == ["Spp1", "Il1b", "Retnla"]
    assert out["CD45_young_same_direction"].tolist() == [True, False, True]
    assert out["CD45_young_sig_same_direction"].tolist() == [True, False, False]
    assert out["empty_same_direction"].isna().all()


def test_benjamini_hochberg_matches_scipy():
    rng = np.random.default_rng(42)
    pvals = rng.uniform(1e-6, 1.0, size=50)
    got = benjamini_hochberg(pvals)
    expected = false_discovery_control(pvals, method="bh")
    np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-12)


def test_add_concordance_counts_unique_datasets_per_sign():
    df = pd.DataFrame(
        {
            "dataset": ["Mac_sorted", "CD45_young", "CD45_old", "Mac_sorted"],
            "cell_type": ["Macrophage"] * 4,
            "contrast": ["ECM_vs_PCL"] * 4,
            "gene": ["Mgl2", "Mgl2", "Mgl2", "Il1b"],
            "log2FC": [1.8, 1.1, 0.9, -1.5],
            "p_adj_BH": [1e-10, 1e-4, 0.01, 1e-8],
        }
    )
    out = add_concordance(df, padj_cut=0.05)
    mgl2 = out[out["gene"] == "Mgl2"]["n_datasets_same_direction"].unique()
    assert list(mgl2) == [3]
    assert int(out[out["gene"] == "Il1b"]["n_datasets_same_direction"].iloc[0]) == 1


def test_recurrence_deduplicates_contrasts_within_same_study():
    long = pd.DataFrame(
        {
            "study": ["GSE175889", "GSE175889", "GSE203099", "GSE175889"],
            "cell_type": ["Macrophage"] * 4,
            "contrast": ["PCL_vs_Saline", "ECM_vs_Saline", "Sponge_vs_Control", "PCL_vs_Saline"],
            "gene": ["Spp1", "Spp1", "Spp1", "OnlyOneStudy"],
            "log2FC": [3.0, 1.0, 2.5, 2.0],
            "p_adj_BH": [1e-5, 1e-3, 1e-6, 1e-4],
        }
    )
    items = [
        ("GSE175889", "PCL_vs_Saline", 1),
        ("GSE175889", "ECM_vs_Saline", 1),
        ("GSE203099", "Sponge_vs_Control", 1),
    ]
    rec = recurrence(long, "Macrophage", items).set_index("gene")
    assert rec.loc["Spp1", "n_contrasts_up"] == 3
    assert rec.loc["Spp1", "n_studies_up"] == 2
    assert rec.loc["OnlyOneStudy", "n_studies_up"] == 1


def test_diagnose_label_alignment_detects_swapped_conditions():
    rng = np.random.default_rng(7)
    n_genes = 200
    base = rng.poisson(50, size=(n_genes, 3)) + 1
    counts = pd.DataFrame(
        {
            "Macrophage_sorted|ECM": base[:, 0],
            "Macrophage_sorted|PCL": base[:, 1],
            "Macrophage_sorted|Saline": base[:, 2],
            "CD45_young|ECM": base[:, 0] + rng.poisson(3, size=n_genes),
            "CD45_young|PCL": base[:, 2] + rng.poisson(3, size=n_genes),
            "CD45_young|Saline": base[:, 1] + rng.poisson(3, size=n_genes),
        },
        index=[f"G{i}" for i in range(n_genes)],
    )
    audit = diagnose_label_alignment(counts, target_sets=("CD45_young",), top_var_genes=200)
    top = audit.iloc[0]
    assert top["mapping_ref_to_target"] == "ECM->ECM, PCL->Saline, Saline->PCL"
    assert not bool(top["is_identity"])
    assert top["mean_spearman_rho"] > 0.85


def _axis_long(lfc_a, lfc_b, padj_a, padj_b, pct=0.3):
    genes = [f"G{i}" for i in range(len(lfc_a))]
    frames = []
    for study, contrast, lfc, padj in (
        ("GSE175889", "ECM_vs_PCL", lfc_a, padj_a),
        ("GSE227908", "MechStim_vs_Standard", lfc_b, padj_b),
    ):
        frames.append(
            pd.DataFrame(
                {
                    "study": study,
                    "cell_type": "Macrophage",
                    "contrast": contrast,
                    "gene": genes,
                    "log2FC": lfc,
                    "p_adj_BH": padj,
                    "pct_expr_group": pct,
                    "pct_expr_ref": pct,
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def test_pair_stats_flipped_axis_or_ci_and_null():
    # 200 genes. On the axis scale (A flipped): 10 up in both, 5 up only in A, 5 up only in B, rest null.
    n = 200
    axis_a = np.zeros(n)
    axis_b = np.zeros(n)
    axis_a[:15] = 2.0
    axis_b[:10] = 2.0
    axis_b[15:20] = 2.0
    padj_a = np.where(axis_a != 0, 1e-6, 0.9)
    padj_b = np.where(axis_b != 0, 1e-6, 0.9)
    long = _axis_long(-axis_a, axis_b, padj_a, padj_b)  # A is stored on the raw ECM_vs_PCL scale
    row = pair_stats(
        long,
        "Macrophage",
        ("GSE175889", "ECM_vs_PCL"),
        ("GSE227908", "MechStim_vs_Standard"),
        -1,
        1,
        "test",
        0.05,
        0.5,
        n_null_draws=200,
        null_strata={"max_bins": 10, "min_genes_per_bin": 50},
        seed=0,
    )
    # Raw 2x2 cells and the raw sample OR are kept.
    assert (row["n_up_both"], row["n_up_A_only"], row["n_up_B_only"], row["n_up_neither"]) == (10, 5, 5, 180)
    assert row["overlap_odds_ratio_up"] == pytest.approx(10 * 180 / 25, abs=0.01)
    # Haldane OR and Woolf CI by hand.
    a, b, c, d = 10.5, 5.5, 5.5, 180.5
    assert row["or_haldane_up"] == pytest.approx(round(a * d / (b * c), 2))
    se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    assert row["overlap_or_up_ci95_low"] == pytest.approx(round(np.exp(np.log(a * d / (b * c)) - 1.96 * se), 2))
    assert row["overlap_or_up_ci95_high"] == pytest.approx(round(np.exp(np.log(a * d / (b * c)) + 1.96 * se), 2))
    # Constant detection (pct=0.3) -> one stratum: the null is drawn, but it is not stratified.
    assert row["null_n_strata"] == 1
    assert row["null_stratified"] is False
    assert row["null_or_up_median"] < 2.0
    assert row["null_or_up_emp_p"] < 0.05
    # No down genes: Haldane OR is defined (all-zero a,b,c), null is NaN.
    assert row["n_down_both"] == 0
    assert row["or_haldane_down"] == pytest.approx(round(0.5 * 200.5 / (0.5 * 0.5), 2))
    assert np.isnan(row["null_or_down_median"])
    assert row["spearman_all_genes"] > 0.5


def test_decoupler_translation_uses_local_hcop_file(tmp_path, monkeypatch):
    """Guards ADR-0006: with the HCOP file in the cwd, decoupler 1.x translates without touching its dead URL."""
    dc = pytest.importorskip("decoupler")
    pytest.importorskip("liana")
    hcop = pd.DataFrame(
        {"human_symbol": ["TGFB1", "MYC"], "mouse_symbol": ["Tgfb1", "Myc"], "support": ["a,b,c", "a,b,c"]}
    )
    hcop.to_csv(tmp_path / "human_mouse_hcop_fifteen_column.txt.gz", sep="\t", index=False)
    monkeypatch.chdir(tmp_path)
    net = pd.DataFrame({"source": ["P", "P"], "target": ["TGFB1", "MYC"], "weight": [1.0, -1.0]})
    out = dc.translate_net(net, columns="target", target_organism="mouse")
    assert sorted(out["target"]) == ["Myc", "Tgfb1"]


def test_collapse_duplicate_edges_keeps_most_significant():
    net = pd.DataFrame(
        {
            "source": ["NFkB", "NFkB", "NFkB"],
            "target": ["Casp4", "Casp4", "Relb"],
            "weight": [2.2, 1.7, 0.9],
            "p_value": [1e-3, 1e-9, 1e-5],
        }
    )
    out = collapse_duplicate_edges(net)
    assert len(out) == 2
    assert out.set_index("target").loc["Casp4", "weight"] == 1.7
