"""Label Scenarios (ADR-0010), fibroblast label audit, Mural panel and annotation-variant sensitivity."""

from __future__ import annotations

import copy
import dataclasses
import importlib.util
import json
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from fbr_meta.config import DEFAULT_CONFIG, SCENARIO_INDEPENDENT, label_scenarios, load_config
from fbr_meta.core import (
    LIBRARY_KEY,
    annotate,
    annotate_labels,
    cell_type_reassignment,
    mural_reassignment,
    resolve_anchors,
    run_de,
    variant_markers,
)
from fbr_meta.stats import (
    apply_label_scenario,
    diagnose_label_alignment,
    label_scenario_summary,
    rank_label_mappings,
    recurrence,
    select_label_scenario,
)

ROOT = Path(__file__).resolve().parents[1]
CONDS = ("ECM", "PCL", "Saline")


def _cfg():
    return load_config(DEFAULT_CONFIG)


def _load_script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _cond_adata(conds, n_per=30, seed=0):
    rng = np.random.default_rng(seed)
    labels = [c for c in conds for _ in range(n_per)]
    x = sparse.csr_matrix(rng.poisson(2.0, size=(len(labels), 5)).astype(np.float32))
    a = ad.AnnData(X=x)
    a.obs_names = [f"c{i}" for i in range(a.n_obs)]
    a.var_names = [f"g{i}" for i in range(5)]
    a.obs["condition"] = pd.Categorical(labels, categories=list(conds))
    return a


# ---------- rotation config and relabelling ----------


def test_rotation_and_inverse_give_the_same_library_pairing():
    cfg = _cfg()
    ls = label_scenarios(cfg)
    assert ls.primary == "as_deposited" and set(ls.cd45_sets) == {"CD45_young", "CD45_old"}
    cd45 = ls.condition_map("CD45_young", "cd45_rotated")
    srt = ls.condition_map(ls.sorted_set, "sorted_rotated")
    # Sorted library deposited x pairs with the CD45 library deposited srt[x] (sorted_rotated) and with the CD45
    # library whose relabelled condition is x (cd45_rotated): the same library, so cd45[srt[x]] == x.
    for x in CONDS:
        assert cd45[srt[x]] == x
    # The pairing is the audit-best rotation: sorted ECM <-> CD45 deposited PCL.
    assert srt["ECM"] == "PCL" and cd45["PCL"] == "ECM"
    # Each scenario touches only its own side.
    assert ls.condition_map(ls.sorted_set, "cd45_rotated") == {c: c for c in CONDS}
    assert ls.condition_map("CD45_old", "sorted_rotated") == {c: c for c in CONDS}


def test_as_deposited_is_identity_for_anndata_and_frames():
    cfg = _cfg()
    a = _cond_adata(CONDS)
    for lib in ("Macrophage_sorted", "CD45_young", "CD45_old"):
        out = apply_label_scenario(a, lib, "as_deposited", cfg)
        assert out is not a
        assert (out.obs["condition"].astype(str) == a.obs["condition"].astype(str)).all()
        assert list(out.obs["condition"].cat.categories) == list(CONDS)
    df = pd.DataFrame({"condition": list(CONDS), "x": [1, 2, 3]})
    pd.testing.assert_frame_equal(apply_label_scenario(df, "CD45_old", "as_deposited", cfg), df)


def test_scenarios_relabel_the_intended_sets_and_never_mutate_input():
    cfg = _cfg()
    a = _cond_adata(CONDS)
    before = a.obs["condition"].astype(str).copy()
    cd = apply_label_scenario(a, "CD45_young", "cd45_rotated", cfg)
    assert dict(zip(before, cd.obs["condition"].astype(str), strict=True)) == {
        "PCL": "ECM",
        "Saline": "PCL",
        "ECM": "Saline",
    }
    assert (
        apply_label_scenario(a, "Macrophage_sorted", "cd45_rotated", cfg).obs["condition"].astype(str) == before
    ).all()
    so = apply_label_scenario(a, "Macrophage_sorted", "sorted_rotated", cfg)
    assert dict(zip(before, so.obs["condition"].astype(str), strict=True)) == {
        "ECM": "PCL",
        "PCL": "Saline",
        "Saline": "ECM",
    }
    assert (a.obs["condition"].astype(str) == before).all()


@pytest.mark.parametrize(
    "mutate, match",
    [
        (lambda g: g.__setitem__("audit_rotation", {"ECM": "PCL", "PCL": "PCL", "Saline": "ECM"}), "permutation"),
        (lambda g: g.__setitem__("audit_rotation", {"ECM": "PCL", "PCL": "ECM"}), "permutation"),
        (lambda g: g.__setitem__("audit_rotation", {"ECM": "PCL", "PCL": "Saline", "Foo": "ECM"}), "permutation"),
        (
            lambda g: (
                g.__setitem__("primary_label_scenario", "sorted_rotated")
                or g.__setitem__("label_scenarios", ["as_deposited", "cd45_rotated"])
            ),
            "primary_label_scenario",
        ),
        (lambda g: g.__setitem__("label_scenarios", ["as_deposited", "made_up"]), "label_scenarios"),
        (lambda g: g.__setitem__("label_scenarios", ["cd45_rotated", "sorted_rotated"]), "as_deposited"),
    ],
)
def test_invalid_label_scenario_config_raises(mutate, match):
    cfg = copy.deepcopy(_cfg())
    mutate(cfg["gse175889"])
    with pytest.raises(ValueError, match=match):
        label_scenarios(cfg)


def test_unknown_scenario_or_condition_raises():
    cfg = _cfg()
    with pytest.raises(ValueError, match="Unknown label scenario"):
        apply_label_scenario(_cond_adata(CONDS), "CD45_old", "flipped", cfg)
    with pytest.raises(ValueError, match="audit_rotation"):
        apply_label_scenario(pd.DataFrame({"condition": ["Sham"]}), "CD45_old", "cd45_rotated", cfg)


# ---------- label_scenario column and primary filter ----------


def test_select_label_scenario_keeps_primary_and_independent_rows():
    df = pd.DataFrame({"label_scenario": ["as_deposited", "sorted_rotated", SCENARIO_INDEPENDENT], "v": [1, 2, 3]})
    assert select_label_scenario(df, "as_deposited")["v"].tolist() == [1, 3]
    assert select_label_scenario(df, "sorted_rotated", include_independent=False)["v"].tolist() == [2]
    no_col = pd.DataFrame({"v": [1]})
    assert select_label_scenario(no_col, "as_deposited") is no_col


def test_figure_inputs_read_only_the_primary_scenario(tmp_path):
    from fbr_meta import figures

    pd.DataFrame(
        {"label_scenario": ["as_deposited", "cd45_rotated", SCENARIO_INDEPENDENT], "dataset": ["a", "b", "c"]}
    ).to_csv(tmp_path / "x.csv", index=False)
    assert figures._read(tmp_path / "x.csv", "as_deposited")["dataset"].tolist() == ["a", "c"]
    # Every scenario-dependent file the figures read goes through the scenario filter.
    src = (ROOT / "src" / "fbr_meta" / "figures.py").read_text()
    for fname in (
        "DE_all_genes_all_datasets.csv",
        "pathway_enrichment_hallmark.csv",
        "meta_all_contrasts_long.csv",
        "meta_severity_axis.csv",
        "macrophage_library_pair_rho.csv",
    ):
        line = next(ln for ln in src.splitlines() if fname in ln)
        assert "_read(" in line and "pd.read_csv" not in line, line
    mk = (ROOT / "scripts" / "make_figures.py").read_text()
    assert "ls = label_scenarios(cfg)" in mk and mk.count("scenario=primary") == 3


def test_run_all_tags_every_label_dependent_output():
    src = (ROOT / "scripts" / "run_all.py").read_text()
    for key in ("de", "rho", "rotation", "pb_meta", "pb", "hallmark", "long", "implant", "severity", "support", "pair"):
        assert re.search(rf'put\(\s*"{key}",\s*tag\(', src), key
    run_all = _load_script("run_all")
    assert set(run_all.AXIS_ROBUSTNESS_FILES) >= {"doublet_removed_per_gene", "contaminant_source_per_gene"}


def test_sorted_rotated_changes_the_severity_axis_on_a_planted_example():
    """Gene Hi is high only in deposited-ECM sorted cells: an ECM_vs_PCL severity gene as deposited. Under
    sorted_rotated the deposited-ECM cells become PCL, so Hi flips and stops being a severity gene."""
    cfg = _cfg()
    rng = np.random.default_rng(1)
    genes = ["Hi"] + [f"B{i}" for i in range(30)]
    blocks, labels = [], []
    for cond in CONDS:
        lam = np.full(len(genes), 5.0)
        lam[0] = 60.0 if cond == "ECM" else 3.0
        blocks.append(rng.poisson(lam, size=(80, len(genes))))
        labels += [cond] * 80
    counts = np.vstack(blocks).astype(np.float32)
    a = ad.AnnData(X=sparse.csr_matrix(np.log1p(counts / counts.sum(1, keepdims=True) * 1e4)))
    a.var_names, a.obs_names = genes, [f"c{i}" for i in range(a.n_obs)]
    a.obs["condition"] = pd.Categorical(labels, categories=list(CONDS))

    ext = pd.DataFrame(
        {
            "study": "EXT",
            "cell_type": "Macrophage",
            "contrast": "MechStim_vs_Standard",
            "gene": genes,
            "log2FC": [3.0] + [0.0] * 30,
            "p_value": [1e-10] + [0.5] * 30,
            "p_adj_BH": [1e-9] + [0.9] * 30,
        }
    )
    items = [("GSE175889", "ECM_vs_PCL", 1), ("EXT", "MechStim_vs_Standard", 1)]
    sev = {}
    for scen in ("as_deposited", "sorted_rotated"):
        rel = apply_label_scenario(a, "Macrophage_sorted", scen, cfg)
        de = run_de(rel, "Macrophage_sorted", "Macrophage", [("ECM", "PCL")], cfg["de"]).assign(study="GSE175889")
        long = pd.concat([de, ext], ignore_index=True)
        sev[scen] = recurrence(long, "Macrophage", items, cfg["de"]["padj_cut"], cfg["de"]["lfc_cut"])
        sev[scen] = sev[scen].set_index("gene")
    assert sev["as_deposited"].loc["Hi", "n_studies_up"] == 2
    assert sev["sorted_rotated"].loc["Hi", "n_studies_up"] < 2


def test_label_scenario_summary_reports_each_scenario_and_reference_genes():
    sev = pd.DataFrame(
        {
            "label_scenario": ["as_deposited"] * 2 + ["sorted_rotated"] * 2,
            "cell_type": "Macrophage",
            "gene": ["A", "B", "A", "B"],
            "n_studies_up": [2, 0, 0, 0],
            "n_studies_down": [0, 2, 0, 2],
        }
    )
    pair_row = {"cell_type": "Macrophage"}
    for d in ("up", "down"):
        pair_row.update(
            {
                f"or_haldane_{d}": 3.0,
                f"overlap_or_{d}_ci95_low": 1.0,
                f"overlap_or_{d}_ci95_high": 9.0,
                f"null_or_{d}_emp_p": 0.01,
            }
        )
    pair = pd.DataFrame([{**pair_row, "label_scenario": s} for s in ("as_deposited", "sorted_rotated")])
    implant = pd.DataFrame(
        {"label_scenario": ["as_deposited", "sorted_rotated"], "n_sets_up": [2, 1], "n_sets_down": [0, 0]}
    )
    pb = pd.DataFrame(
        {"label_scenario": ["as_deposited", "sorted_rotated"], "contrast": "ECM_vs_PCL", "padj": [0.01, 0.2]}
    )
    out = label_scenario_summary(sev, pair, implant, pb, ["as_deposited", "sorted_rotated"], 2).set_index(
        "label_scenario"
    )
    assert out.loc["as_deposited", ["sev_A", "sev_B"]].tolist() == ["up", "down"]
    assert out.loc["sorted_rotated", ["sev_A", "sev_B"]].tolist() == ["absent", "down"]
    assert out.loc["as_deposited", "n_implant_vs_saline"] == 1 and out.loc["sorted_rotated", "n_implant_vs_saline"] == 0
    assert out.loc["sorted_rotated", "pseudobulk_ECM_vs_PCL_n_padj_lt_0.05"] == 0


# ---------- fibroblast label audit ----------


def _fib_counts(target_order, seed=0):
    rng = np.random.default_rng(seed)
    n_genes = 400
    base = rng.gamma(2.0, 50.0, size=n_genes)
    effect = {c: np.exp(rng.normal(0, 0.8, size=n_genes)) for c in CONDS}
    cols = {}
    for c in CONDS:
        cols[f"Fib_early|{c}"] = rng.poisson(base * effect[c])
    for deposited, true in zip(CONDS, target_order, strict=True):
        cols[f"Fib_late|{deposited}"] = rng.poisson(base * effect[true])
    return pd.DataFrame(cols)


def test_fibroblast_audit_ranks_correct_labelling_first_and_a_swap_lower():
    kw = {"ref_set": "Fib_early", "target_sets": ("Fib_late",), "conditions": CONDS, "top_var_genes": 300}
    ok = rank_label_mappings(diagnose_label_alignment(_fib_counts(CONDS), **kw))
    assert ok.loc[ok["is_identity"], "rank_in_target"].item() == 1
    swapped = rank_label_mappings(diagnose_label_alignment(_fib_counts(("PCL", "ECM", "Saline")), **kw))
    assert swapped.loc[swapped["is_identity"], "rank_in_target"].item() > 1
    best = swapped.sort_values("mean_spearman_rho", ascending=False).iloc[0]
    assert best["mapping_ref_to_target"] == "ECM->PCL, PCL->ECM, Saline->Saline"


# ---------- Mural panel and annotation variants ----------


def _clustered_adata(cluster_profiles, n_per=40, n_bg=150, seed=0):
    """log1p(CP10K) AnnData; each cluster has its own planted marker means on top of background genes."""
    rng = np.random.default_rng(seed)
    planted = sorted({g for prof in cluster_profiles for g in prof})
    genes = planted + [f"bg{i}" for i in range(n_bg)]
    bg_lam = np.concatenate([np.zeros(len(planted)), np.geomspace(0.2, 200.0, n_bg)])  # spread for control bins
    blocks, leiden = [], []
    for k, prof in enumerate(cluster_profiles):
        lam = bg_lam.copy()
        lam[: len(planted)] = [prof.get(g, 0.2) for g in planted]
        blocks.append(rng.poisson(lam, size=(n_per, len(genes))))
        leiden += [str(k)] * n_per
    counts = np.vstack(blocks).astype(np.float32)
    a = ad.AnnData(X=sparse.csr_matrix(np.log1p(counts / counts.sum(1, keepdims=True) * 1e4)))
    a.var_names, a.obs_names = genes, [f"c{i}" for i in range(a.n_obs)]
    a.obs["leiden"] = pd.Categorical(leiden)
    a.obs[LIBRARY_KEY] = np.where(np.arange(a.n_obs) % 2 == 0, "lib1", "lib2")
    a.obs["condition"] = np.where(a.obs[LIBRARY_KEY] == "lib1", "ECM", "PCL")
    return a


FIB = {"Col1a1": 40.0, "Col1a2": 40.0, "Col3a1": 40.0, "Pdgfra": 30.0, "Dcn": 40.0, "Lum": 40.0}
MURAL = {"Rgs5": 150.0, "Kcnj8": 150.0, "Notch3": 150.0, "Myh11": 150.0}


def test_mural_panel_moves_planted_rgs5_cells_out_of_fibroblast():
    markers = {"Fibroblast": list(FIB), "Mural": list(MURAL)}
    pericyte_like = {**FIB, **MURAL}  # collagen-positive, plus the Mural panel
    a = _clustered_adata([FIB, pericyte_like, {"Pecam1": 40.0}])
    without = annotate_labels(a, {"Fibroblast": list(FIB)})
    assert (without[a.obs["leiden"].isin(["0", "1"])] == "Fibroblast").all()
    annotate(a, markers)
    out = mural_reassignment(a, markers, 0, dataset="toy")
    assert out["n_fibroblast_to_mural"].sum() == 40
    assert out["n_moved_out"].sum() == 40 and out["n_moved_in"].sum() == 0
    assert (a.obs.loc[a.obs["leiden"] == "0", "cell_type"] == "Fibroblast").all()


def test_mural_panel_from_config_has_no_acta2():
    mural = _cfg()["markers"]["Mural"]
    assert mural == ["Rgs5", "Kcnj8", "Notch3", "Myh11"] and "Acta2" not in mural


def test_annotation_variant_moves_s100a8a9_high_cluster_into_macrophage():
    cfg = _cfg()
    variant_panel = cfg["robustness"]["annotation_variants"]["no_s100a8a9_neutrophil"]
    mac = {g: 20.0 for g in cfg["markers"]["Macrophage"]}
    neut = {g: 20.0 for g in cfg["markers"]["Neutrophil"] + variant_panel["Neutrophil"]}
    s100_mac = {**{g: 8.0 for g in mac}, "S100a8": 1000.0, "S100a9": 1000.0}  # macrophages, S100a8/9-high
    a = _clustered_adata([mac, neut, s100_mac])
    base = {"Macrophage": cfg["markers"]["Macrophage"], "Neutrophil": cfg["markers"]["Neutrophil"]}
    annotate(a, base)
    assert (a.obs.loc[a.obs["leiden"] == "2", "cell_type"] == "Neutrophil").all()
    variant = annotate_labels(
        a, variant_markers(base, cfg["robustness"]["annotation_variants"]["no_s100a8a9_neutrophil"])
    )
    assert (variant[a.obs["leiden"] == "2"] == "Macrophage").all()
    assert (variant[a.obs["leiden"] == "1"] == "Neutrophil").all()
    tab = cell_type_reassignment(a.obs, a.obs["cell_type"], variant, "Macrophage", dataset="toy")
    assert tab["n_moved_in"].sum() == 40 and tab["n_moved_out"].sum() == 0
    assert all(s.startswith("Neutrophil:") for s in tab["moved_in_from"])


def test_variant_markers_rejects_unknown_panels():
    with pytest.raises(ValueError, match="unknown marker panels"):
        variant_markers({"Macrophage": ["Cd68"]}, {"Neutro": ["Ngp"]})


# ---------- ledger ----------


def test_numbers_add_suffixes_non_primary_scenarios(tmp_path):
    cn = _load_script("collect_numbers")
    n = cn.Numbers(tmp_path, primary="as_deposited")
    n.add("severity.n_up", 5, "f.csv")
    n.add("severity.n_up", 3, "f.csv", label_scenario="sorted_rotated")
    n.add("mural.n", 7, "m.csv", label_scenario=SCENARIO_INDEPENDENT)
    keys = [(r["key"], r["label_scenario"]) for r in n.rows]
    assert keys == [
        ("severity.n_up", "as_deposited"),
        ("severity.n_up.sorted_rotated", "sorted_rotated"),
        ("mural.n", SCENARIO_INDEPENDENT),
    ]
    pd.DataFrame({"label_scenario": ["as_deposited", "sorted_rotated"], "v": [1, 2]}).to_csv(tmp_path / "t.csv")
    assert n.read("t.csv")["v"].tolist() == [1]
    assert n.read("t.csv", "sorted_rotated")["v"].tolist() == [2]


def test_primary_switch_to_sorted_rotated_drives_figures_and_ledger(tmp_path):
    """Flipping gse175889.primary_label_scenario must move figure inputs and un-suffixed ledger keys with it,
    including per-condition summaries built before the scenario loop (program scores, cell counts)."""
    from fbr_meta import figures

    cfg = _cfg()
    cfg["gse175889"]["primary_label_scenario"] = "sorted_rotated"
    ls = label_scenarios(cfg)
    assert ls.primary == "sorted_rotated"
    run_all, cn = _load_script("run_all"), _load_script("collect_numbers")
    sorted_set, fib = ls.sorted_set, cfg["gse175889"]["primary"]["Fibroblast"]
    label_sets = {sorted_set, *ls.cd45_sets}
    n_cells = {"ECM": 10, "PCL": 20, "Saline": 30}

    counts = pd.DataFrame(
        [
            {"cell_type": ct, "condition": c, "n_cells": n_cells[c], "dataset": ds}
            for ds, ct in ((sorted_set, "Macrophage"), (fib, "Fibroblast"))
            for c in CONDS
        ]
    )
    programs = pd.DataFrame(
        [
            {"condition": c, "program": "mac_x", "mean_score": n_cells[c] / 10, "frac_above_zero": 0.5, "dataset": ds}
            for ds in (sorted_set, fib)
            for c in CONDS
        ]
    )
    run_all.expand_condition_tables(counts, label_sets, ls, cfg).to_csv(
        tmp_path / "cell_counts_by_type_and_condition.csv", index=False
    )
    run_all.expand_condition_tables(programs, label_sets, ls, cfg).to_csv(
        tmp_path / "program_scores_by_condition.csv", index=False
    )
    relabel = ls.condition_map(sorted_set, "sorted_rotated")
    assert any(k != v for k, v in relabel.items())
    expected = {relabel[c]: n_cells[c] for c in CONDS}

    # (a) figure input: primary rows for the sorted set carry sorted_rotated labels; fibroblast rows are shared.
    prog = figures._read(tmp_path / "program_scores_by_condition.csv", ls.primary)
    mac = prog[prog["dataset"] == sorted_set]
    assert set(mac["label_scenario"]) == {"sorted_rotated"}
    assert dict(zip(mac["condition"], mac["mean_score"] * 10, strict=True)) == expected
    assert set(prog.loc[prog["dataset"] == fib, "label_scenario"]) == {SCENARIO_INDEPENDENT}
    line = next(ln for ln in Path(figures.__file__).read_text().splitlines() if "program_scores_by_condition" in ln)
    assert "_read(" in line and "scenario" in line, line

    # (b) ledger: ordinary keys are un-suffixed and tagged with the configured primary; explicit others suffixed.
    n = cn.Numbers(tmp_path, ls.primary)
    cn.cells(n, cfg)
    n.add("scenario.x", 1, "s.csv", label_scenario="as_deposited")
    rows = {r["key"]: r for r in n.rows}
    for cond, val in expected.items():
        r = rows[f"cells.{sorted_set}.Macrophage.{cond}"]
        assert (r["value"], r["label_scenario"]) == (val, "sorted_rotated")
    assert not any(k.endswith(".sorted_rotated") for k in rows)
    assert rows["scenario.x.as_deposited"]["label_scenario"] == "as_deposited"


# ---------- review hardening ----------


def _summary_csv(path, scenarios, pb_values):
    rows = []
    for scen, n_up, pbv in zip(scenarios, (4, 1, 2), pb_values, strict=False):
        r = {"label_scenario": scen, "n_severity_up": n_up, "n_severity_down": 0, "n_implant_vs_saline": 3}
        for d in ("up", "down"):
            r.update(
                {f"or_haldane_{d}": 2.0, f"or_{d}_ci95_low": 1.0, f"or_{d}_ci95_high": 4.0, f"null_or_{d}_emp_p": 0.1}
            )
        r["pseudobulk_ECM_vs_PCL_n_padj_lt_0.05"] = pbv
        r["sev_A"] = "up" if scen == "as_deposited" else "absent"
        rows.append(r)
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, index=False)


def test_s2_legend_resolves_by_label_scenario_and_lists_only_present_scenarios(tmp_path):
    """F1/F2/U6: with sorted_rotated primary and no cd45_rotated rows, the legend attributes each count to its
    own scenario and never describes the absent scenario; a missing pseudobulk contrast is 'unavailable'."""
    cn, mk = _load_script("collect_numbers"), _load_script("make_figures")
    _summary_csv(
        tmp_path / "robustness" / "label_scenario_summary.csv", ["as_deposited", "sorted_rotated"], [5, np.nan]
    )
    n = cn.Numbers(tmp_path, primary="sorted_rotated")
    cn.scenario_summary(n, _cfg())
    ledger = pd.DataFrame(n.rows)
    pb = ledger[ledger["key"].str.startswith("scenario.pseudobulk")].set_index("label_scenario")["value"]
    assert pb["as_deposited"] == 5 and pb["sorted_rotated"] == "unavailable"
    ls = dataclasses.replace(label_scenarios(_cfg()), primary="sorted_rotated")
    text = mk.figure_s2_legend(ledger, ls)
    assert "2 Label Scenarios" in text and "cd45 rotated" not in text and "CD45-enriched" not in text
    assert "as deposited: 4 up" in text and "sorted rotated (primary): 1 up" in text
    assert mk.scenario_value(ledger, "scenario.severity.Macrophage.n_up", "sorted_rotated") == "1"
    assert mk.scenario_value(ledger, "scenario.severity.Macrophage.n_up", "as_deposited") == "4"
    assert mk.figure_s2_legend(ledger[~ledger["key"].str.startswith("scenario.")], ls) == ""


def test_s2_legend_states_the_relabelling_condition_map_applies():
    """The legend names each relabelling exactly as ``condition_map`` applies it: the sorted set by
    ``audit_rotation`` itself, the CD45 sets by its inverse (never the reverse)."""
    mk, ls = _load_script("make_figures"), label_scenarios(_cfg())

    def phrase(mapping):
        moved = [(d, mapping[d]) for d in ls.rotation if mapping[d] != d]
        return ", ".join([f"deposited {moved[0][0]} read as {moved[0][1]}", *(f"{d} as {n}" for d, n in moved[1:])])

    sorted_map = ls.condition_map(ls.sorted_set, "sorted_rotated")
    cd45_maps = [ls.condition_map(s, "cd45_rotated") for s in ls.cd45_sets]
    assert sorted_map == ls.rotation and all(m == {v: k for k, v in ls.rotation.items()} for m in cd45_maps)
    assert ls.condition_map(ls.sorted_set, "cd45_rotated") == {c: c for c in ls.rotation}
    assert all(ls.condition_map(s, "sorted_rotated") == {c: c for c in ls.rotation} for s in ls.cd45_sets)

    sorted_text, cd45_text = mk.scenario_text(ls, "sorted_rotated"), mk.scenario_text(ls, "cd45_rotated")
    assert f"the sorted set relabelled ({phrase(sorted_map)})" in sorted_text
    assert "CD45" not in sorted_text and "severity axis" in sorted_text
    assert f"the CD45-enriched sets relabelled ({phrase(cd45_maps[0])})" in cd45_text
    assert "sorted set" not in cd45_text and "severity axis" not in cd45_text
    # Pinned against the shipped config so a silent direction flip in code or config fails loudly.
    assert phrase(sorted_map) == "deposited ECM read as PCL, PCL as Saline, Saline as ECM"
    assert phrase(cd45_maps[0]) == "deposited ECM read as Saline, PCL as ECM, Saline as PCL"
    assert mk.scenario_text(ls, "as_deposited") == "condition labels as deposited"


def test_write_optional_removes_stale_output_when_analysis_is_disabled(tmp_path):
    run_all = _load_script("run_all")
    path = tmp_path / "mural_reassignment.csv"
    run_all.write_optional([pd.DataFrame({"a": [1]})], path, SCENARIO_INDEPENDENT)
    assert pd.read_csv(path)["label_scenario"].tolist() == [SCENARIO_INDEPENDENT]
    run_all.write_optional([], path, SCENARIO_INDEPENDENT)
    assert not path.exists()
    run_all.write_optional([], path)  # nothing to remove: no error


def test_numbers_scen_preserves_scenario_independent_source():
    cn = _load_script("collect_numbers")
    n = cn.Numbers(Path("."), primary="sorted_rotated")
    indep = pd.DataFrame({"label_scenario": [SCENARIO_INDEPENDENT] * 2})
    mixed = pd.DataFrame({"label_scenario": ["sorted_rotated", SCENARIO_INDEPENDENT]})
    assert n.scen(indep) == SCENARIO_INDEPENDENT
    assert n.scen(pd.DataFrame({"v": [1]})) == SCENARIO_INDEPENDENT
    assert n.scen(mixed) == "sorted_rotated"
    assert n.scen(next(indep.itertuples())) == SCENARIO_INDEPENDENT
    n.add("fib.x", 1, "f.csv", label_scenario=n.scen(indep))
    assert n.rows[-1]["key"] == "fib.x" and n.rows[-1]["label_scenario"] == SCENARIO_INDEPENDENT


def test_apply_label_scenario_extends_categories_instead_of_nan():
    """F5: a Categorical whose categories lack a rotated label must not turn that label into NaN."""
    cfg = _cfg()
    a = _cond_adata(("ECM", "PCL"))
    a.obs["condition"] = pd.Categorical(a.obs["condition"].astype(str), categories=["ECM", "PCL"])
    out = apply_label_scenario(a, "Macrophage_sorted", "sorted_rotated", cfg)
    cmap = label_scenarios(cfg).condition_map("Macrophage_sorted", "sorted_rotated")
    assert not out.obs["condition"].isna().any()
    assert out.obs["condition"].astype(str).tolist() == [cmap[c] for c in a.obs["condition"].astype(str)]
    cats = list(out.obs["condition"].cat.categories)
    assert cats[:2] == ["ECM", "PCL"] and set(cats) >= set(out.obs["condition"].astype(str))


def test_resolve_anchors_drops_scenario_severity_genes_and_enforces_minimum():
    """U1: anchors that are severity genes under a scenario are dropped for that scenario, not a run abort."""
    anchors = ["Retnlg", "Ngp", "Camp", "Ltf", "Csf3r"]
    assert resolve_anchors(anchors, ["Spp1"], 3) == (anchors, [])
    kept, dropped = resolve_anchors(anchors, ["Ngp", "Ltf", "Spp1"], 3)
    assert kept == ["Retnlg", "Camp", "Csf3r"] and dropped == ["Ngp", "Ltf"]
    with pytest.raises(ValueError, match="min_anchors"):
        resolve_anchors(anchors, ["Ngp", "Ltf", "Camp"], 3)
    assert int(_cfg()["robustness"]["contaminant_source"]["min_anchors"]) >= 3
    src = (ROOT / "scripts" / "run_all.py").read_text()
    assert "check_anchor_disjoint(" not in src and "anchors_dropped=" in src


def test_label_scenario_summary_selects_axis_pair_row_and_cell_type():
    """U8/U9: the pair row is the named severity-axis analysis; implant/pseudobulk counts are macrophage-only."""
    sev = pd.DataFrame(
        {
            "label_scenario": "as_deposited",
            "cell_type": "Macrophage",
            "gene": ["A"],
            "n_studies_up": [2],
            "n_studies_down": [0],
        }
    )
    base = {"label_scenario": "as_deposited", "cell_type": "Macrophage"}
    rows = []
    for analysis, orv in (("A. other", 99.0), ("B. severity axis", 3.0)):
        r = {**base, "analysis": analysis}
        for d in ("up", "down"):
            r.update(
                {
                    f"or_haldane_{d}": orv,
                    f"overlap_or_{d}_ci95_low": 1.0,
                    f"overlap_or_{d}_ci95_high": 9.0,
                    f"null_or_{d}_emp_p": 0.01,
                }
            )
        rows.append(r)
    pair = pd.DataFrame(rows)
    implant = pd.DataFrame(
        {
            "label_scenario": "as_deposited",
            "cell_type": ["Macrophage", "Fibroblast"],
            "n_sets_up": [2, 2],
            "n_sets_down": [0, 0],
        }
    )
    pb = pd.DataFrame(
        {
            "label_scenario": "as_deposited",
            "cell_type": ["Macrophage", "Fibroblast"],
            "contrast": "ECM_vs_PCL",
            "padj": [0.01, 0.01],
        }
    )
    out = label_scenario_summary(sev, pair, implant, pb, ["as_deposited"], 2, pair_analysis="B. severity axis")
    assert out.loc[0, "or_haldane_up"] == 3.0
    assert out.loc[0, "n_implant_vs_saline"] == 1 and out.loc[0, "pseudobulk_ECM_vs_PCL_n_padj_lt_0.05"] == 1
    with pytest.raises(ValueError, match="pair_stats rows"):
        label_scenario_summary(sev, pair, implant, pb, ["as_deposited"], 2)
    assert _load_script("run_all").SEVERITY_PAIR_ANALYSIS == "B. severity axis"


def test_annotate_scores_x_even_when_raw_differs():
    """U10: annotate() and annotate_labels() score the same matrix (.X), whatever .raw holds."""
    a = _clustered_adata([FIB, MURAL, {"Pecam1": 40.0}])
    markers = {"Fibroblast": list(FIB), "Mural": list(MURAL)}
    ref = annotate_labels(a, markers)
    b = a.copy()
    flipped = a.copy()
    flipped.X = flipped.X[::-1]  # raw with a different cell-to-row pairing
    b.raw = flipped
    annotate(b, markers)
    assert (b.obs["cell_type"].astype(str).to_numpy() == ref.astype(str).to_numpy()).all()


def test_main_figures_follow_primary_and_keep_independent_inputs(tmp_path):
    """U7: Figures 1, 2 and S1 read scenario-tagged inputs through the primary filter (sorted_rotated rows when it
    is primary) and the label audit, tagged scenario-independent, survives that filter intact."""
    import ast

    from fbr_meta import figures

    tree = ast.parse(Path(figures.__file__).read_text())
    funcs = {f.name: f for f in tree.body if isinstance(f, ast.FunctionDef)}
    for name in ("figure1", "figure2", "figure_s1"):
        for call in (c for c in ast.walk(funcs[name]) if isinstance(c, ast.Call)):
            fn = ast.unparse(call.func)
            if fn == "_read":
                assert ast.unparse(call.args[1]) == "scenario", (name, ast.unparse(call))
            elif fn == "pd.read_csv":
                assert "label_permutation_audit" in ast.unparse(call), (name, ast.unparse(call))
    df = pd.DataFrame(
        {"label_scenario": ["as_deposited", "sorted_rotated", "cd45_rotated", SCENARIO_INDEPENDENT], "v": [1, 2, 3, 4]}
    )
    df.to_csv(tmp_path / "x.csv", index=False)
    assert figures._read(tmp_path / "x.csv", "sorted_rotated")["v"].tolist() == [2, 4]
    audit = pd.DataFrame({"label_scenario": SCENARIO_INDEPENDENT, "rank_in_target": [1, 2]})
    audit.to_csv(tmp_path / "audit.csv", index=False)
    assert len(figures._read(tmp_path / "audit.csv", "sorted_rotated")) == 2
    src = (ROOT / "scripts" / "run_all.py").read_text()
    assert "tag(mac_audit, SCENARIO_INDEPENDENT)" in src and "tag(fib_audit, SCENARIO_INDEPENDENT)" in src


def test_make_figures_refuses_a_run_made_with_a_different_config(tmp_path):
    mk = _load_script("make_figures")
    with pytest.raises(SystemExit, match="run_all.py first"):
        mk.verify_config(tmp_path, DEFAULT_CONFIG)
    (tmp_path / "run_info.json").write_text(json.dumps({"config_sha256": "0" * 64}))
    with pytest.raises(SystemExit, match="config_sha256 mismatch"):
        mk.verify_config(tmp_path, DEFAULT_CONFIG)
    (tmp_path / "run_info.json").write_text(json.dumps({"config_sha256": mk.sha256_file(DEFAULT_CONFIG)}))
    mk.verify_config(tmp_path, DEFAULT_CONFIG)  # matching hash: no exit
