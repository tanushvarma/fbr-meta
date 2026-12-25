import pandas as pd

from fbr_meta.enrichment import hallmark_enrichment, load_gmt, load_hcop_human_to_mouse, translate_gene_sets
from fbr_meta.timecourse import classify_timecourse


def _de(rows):
    return pd.DataFrame(rows, columns=["contrast", "gene", "log2FC", "p_adj_BH"])


def test_classify_timecourse_categories():
    early = _de(
        [
            ("PCL_vs_Saline", "Saa3", 2.0, 1e-6),
            ("PCL_vs_Saline", "Ccl2", 1.5, 1e-4),
            ("PCL_vs_Saline", "Fmod", -1.0, 1e-5),
            ("PCL_vs_Saline", "Late1", 0.1, 0.9),
            ("PCL_vs_Saline", "Quiet", 0.1, 0.9),
            ("PCL_vs_Saline", "GoneLate", 1.2, 1e-5),
        ]
    )
    late = _de(
        [
            ("PCL_vs_Saline", "Saa3", 1.2, 1e-3),
            ("PCL_vs_Saline", "Ccl2", 0.2, 0.5),
            ("PCL_vs_Saline", "Fmod", 0.9, 1e-3),
            ("PCL_vs_Saline", "Late1", -1.4, 1e-4),
            ("PCL_vs_Saline", "Quiet", 0.0, 1.0),
            ("PCL_vs_Saline", "NewLate", -2.0, 1e-6),
        ]
    )
    out = classify_timecourse(early, late).set_index("gene")
    cat = out["category"]
    assert cat["Saa3"] == "persistent"
    assert cat["Ccl2"] == "resolved"
    assert cat["Fmod"] == "reversed"
    assert cat["Late1"] == "late"
    assert cat["Quiet"] == "not_significant"
    assert cat["GoneLate"] == "below_detection_late"
    assert cat["NewLate"] == "below_detection_early"
    assert out.loc["GoneLate", "direction"] == 1
    assert out.loc["NewLate", "direction"] == -1


def test_classify_timecourse_skips_contrast_missing_at_one_time_point():
    early = _de([("PCL_vs_Saline", "Saa3", 2.0, 1e-6), ("ECM_vs_PCL", "Retnla", 2.0, 1e-6)])
    late = _de([("PCL_vs_Saline", "Saa3", 1.2, 1e-3)])
    out = classify_timecourse(early, late)
    assert set(out["contrast"]) == {"PCL_vs_Saline"}


def _write_hcop(path, rows):
    pd.DataFrame(rows, columns=["human_symbol", "mouse_symbol", "support"]).to_csv(path, sep="\t", index=False)


def test_hcop_map_matches_decoupler_rule(tmp_path):
    hcop = tmp_path / "human_mouse_hcop_fifteen_column.txt.gz"
    _write_hcop(
        hcop,
        [
            ("SPP1", "Spp1", "a,b,c"),
            ("SPP1", "Spp1", "a,b,c,d"),  # repeated pair: still one ortholog
            ("TIMP1", "Timp1", "a,b"),  # too little evidence
            ("HLA-DRA", "H2-Ea", "a,b,c"),
            ("CCL3", "Ccl3", "a,b,c"),
            ("CCL3", "Ccl3l1", "a,b,c"),  # two mouse orthologs: dropped
        ],
    )
    h2m = load_hcop_human_to_mouse(hcop, min_evidence=3)
    assert h2m == {"SPP1": "Spp1", "HLA-DRA": "H2-Ea"}


def test_hallmark_enrichment_finds_planted_set(tmp_path):
    gmt = tmp_path / "toy.gmt"
    gmt.write_text("HALLMARK_A\tna\tSPP1\tTIMP1\tHLA-DRA\nHALLMARK_B\tna\tAPOE\tLTC4S\tPLTP\n")
    h2m = {"SPP1": "Spp1", "TIMP1": "Timp1", "HLA-DRA": "H2-Ea", "APOE": "Apoe", "LTC4S": "Ltc4s", "PLTP": "Pltp"}
    sets, coverage = translate_gene_sets(load_gmt(gmt), h2m)
    assert sets["HALLMARK_A"] == {"Spp1", "Timp1", "H2-Ea"}  # H2-Ea is missed by upper-casing
    assert coverage.set_index("pathway").loc["HALLMARK_A", "n_mouse"] == 3

    genes = ["Spp1", "Timp1", "H2-Ea", "Apoe", "Ltc4s", "Pltp"] + [f"G{i}" for i in range(60)]
    lfc = [2.0, 1.8, 1.5, 0.0, 0.0, 0.0] + [0.0] * 60
    de = pd.DataFrame(
        {
            "dataset": "Fibroblast_sorted",
            "cell_type": "Fibroblast",
            "contrast": "PCL_vs_Saline",
            "gene": genes,
            "log2FC": lfc,
            "p_adj_BH": [1e-6 if x else 1.0 for x in lfc],
        }
    )
    res = hallmark_enrichment(de, sets)
    top = res.iloc[0]
    assert top["pathway"] == "HALLMARK_A"
    assert top["direction"] == "up_in_PCL"
    assert top["n_overlap"] == 3
    assert top["p_adj_BH"] < 0.05
