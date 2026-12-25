"""Provenance Audit (ADR-0012): Cross-Deposit Identity, age audit, four-library audit panels, runner contracts.

All fixtures are synthetic and offline."""

from __future__ import annotations

import ast
import copy
import importlib.util
import json
import re
import sys
from itertools import permutations
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from scipy.stats import spearmanr

from fbr_meta.config import DEFAULT_CONFIG, label_scenarios, load_config
from fbr_meta.provenance import (
    Library,
    _relation,
    age_audit,
    barcode_join,
    core_barcodes,
    identity_outcome,
    injection_audit,
    integer_counts,
    log_cpm,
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
    total_umi,
    unique_genes,
)
from fbr_meta.run_manifest import load_manifest, record_outputs, start_manifest, start_time
from fbr_meta.stats import diagnose_label_alignment

ROOT = Path(__file__).resolve().parents[1]
CONDS = ("ECM", "PCL", "Saline")


def _script(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------- Cross-Deposit Identity


def _bc(i: int) -> str:
    return "".join("ACGT"[(i >> (2 * k)) & 3] for k in range(16))


def _deposit(seed: int = 0, n_cells: int = 30, n_genes: int = 25) -> dict[str, Library]:
    rng = np.random.default_rng(seed)
    genes = pd.Index([f"G{j}" for j in range(n_genes)])
    libs = {}
    for k, cond in enumerate(CONDS):
        x = rng.poisson(1.0 + k, size=(n_cells, n_genes))
        bcs = pd.Index([_bc(1000 * k + i) for i in range(n_cells)])
        libs[cond] = Library(cond, bcs, genes, integer_counts(x, cond))
    return libs


def _drift(lib: Library, name: str, seed: int = 1, zero_gene: bool = True) -> Library:
    """Same cells in another deposit's format: shuffled cells and genes, an extra all-zero gene."""
    rng = np.random.default_rng(seed)
    dense = pd.DataFrame(lib.x.toarray(), index=lib.barcodes, columns=lib.genes)
    dense = dense.iloc[rng.permutation(len(dense)), rng.permutation(dense.shape[1])]
    if zero_gene:
        dense["Zz_only_here"] = 0
    return Library(name, pd.Index(dense.index), pd.Index(dense.columns), integer_counts(dense.to_numpy(), name))


def _cond(libs: dict[str, Library], labels: dict[str, str] | None = None) -> dict[str, str]:
    return {k: (labels or {}).get(k, k) for k in libs}


def test_cell_names_normalise_to_the_acgt_core_across_formats():
    bc = _bc(7)
    mangled = core_barcodes([f"X2_{bc}.1"], r"^X?\d+_([ACGT]+)[.-]\d+$", "a")
    meta = core_barcodes([f"2_{bc}-1"], r"^X?\d+_([ACGT]+)[.-]\d+$", "a")
    gse175889 = core_barcodes([f"Macrophage_young_1wk_PCL-{bc}"], r"-([ACGT]+)$", "b")
    assert list(mangled) == list(meta) == list(gse175889) == [bc]
    with pytest.raises(ValueError, match="no ACGT barcode"):
        core_barcodes(["Macrophage_young_1wk_PCL-ACGN"], r"-([ACGTN]+)$", "b")
    assert {k: list(v) for k, v in split_by_library(["X1_A.1", "X2_C.1", "X1_G.1"], r"^X?(\d+)_").items()} == {
        "1": [0, 2],
        "2": [1],
    }


def test_exact_match_under_format_drift_is_diagonal_identical():
    a = _deposit()
    b = {f"B_{k}": _drift(v, f"B_{k}") for k, v in a.items()}
    table = match_matrices(a, b, _cond(a), {f"B_{k}": k for k in a})
    diag = table[table["same_condition_label"]]
    assert diag["identical_modulo_zero_genes"].all() and diag["identical_on_intersection"].all()
    assert not diag["identical_exact_shape"].any()  # the extra all-zero gene
    assert (diag["n_mismatch"] == 0).all() and (diag["umi_genes_only_b"] == 0).all()
    assert not table.loc[~table["same_condition_label"], "identical_on_intersection"].any()
    assert identity_outcome(table) == "diagonal_identical"

    exact = {f"B_{k}": _drift(v, f"B_{k}", zero_gene=False) for k, v in a.items()}
    t2 = match_matrices(a, exact, _cond(a), {f"B_{k}": k for k in a})
    assert t2.loc[t2["same_condition_label"], "identical_exact_shape"].all()


def test_single_plus_one_perturbation_is_detected():
    a = _deposit()
    b = {f"B_{k}": _drift(v, f"B_{k}") for k, v in a.items()}
    pcl = b["B_PCL"]
    x = pcl.x.tolil()
    x[3, 4] = x[3, 4] + 1
    b["B_PCL"] = Library("B_PCL", pcl.barcodes, pcl.genes, x.tocsr())
    table = match_matrices(a, b, _cond(a), {f"B_{k}": k for k in a})
    row = table[(table["library_a"] == "PCL") & (table["library_b"] == "B_PCL")].iloc[0]
    assert row["n_mismatch"] == 1 and row["max_abs_diff"] == 1
    assert not row["identical_on_intersection"] and not row["identical_modulo_zero_genes"]
    assert identity_outcome(table) == "partial_overlap"


def test_library_swap_shows_off_diagonal():
    a = _deposit()
    b = {f"B_{k}": _drift(v, f"B_{k}") for k, v in a.items()}
    labels = {"B_ECM": "ECM", "B_PCL": "Saline", "B_Saline": "PCL"}  # B's PCL/Saline labels swapped
    table = match_matrices(a, b, _cond(a), labels)
    ident = table[table["identical_modulo_zero_genes"]]
    assert len(ident) == 3 and set(ident["condition_a"] + ">" + ident["condition_b"]) == {
        "ECM>ECM",
        "PCL>Saline",
        "Saline>PCL",
    }
    assert identity_outcome(table) == "off_diagonal_identical"


def test_duplicate_gene_with_counts_in_any_copy_refuses_all_zero_duplicate_is_dropped():
    genes = pd.Index(["A", "B", "B", "C"])
    bcs = pd.Index([_bc(i) for i in range(3)])
    zero_dup = Library("z", bcs, genes, integer_counts(np.array([[1, 0, 0, 3]] * 3), "z"))
    clean, dropped = unique_genes(zero_dup)
    assert list(clean.genes) == ["A", "C"] and dropped == ["B"]  # both all-zero copies go, never summed
    # Deposited dimensions are kept for n_genes_* and the exact-shape boolean.
    row = match_matrices({"z": zero_dup}, {"y": zero_dup}, {"z": "x"}, {"y": "x"}).iloc[0]
    assert row["n_genes_a"] == row["n_genes_b"] == 4 and row["n_genes_intersect"] == 2
    assert row["identical_modulo_zero_genes"] and not row["identical_exact_shape"]
    one_copy = Library("o", bcs, genes, integer_counts(np.array([[1, 2, 0, 3]] * 3), "o"))  # one copy expressed
    both = Library("n", bcs, genes, integer_counts(np.array([[1, 2, 5, 3]] * 3), "n"))
    for lib in (one_copy, both):
        with pytest.raises(ValueError, match="duplicate gene names with counts"):
            unique_genes(lib)
        with pytest.raises(ValueError, match="duplicate gene names with counts"):
            match_matrices({"n": lib}, {"z": zero_dup}, {"n": "x"}, {"z": "x"})


def test_barcodes_must_be_unique_within_a_library_but_may_recur_across_libraries():
    genes = pd.Index(["A", "B"])
    with pytest.raises(ValueError, match="not unique within the library"):
        Library("d", pd.Index([_bc(1), _bc(1)]), genes, integer_counts(np.ones((2, 2), int), "d"))
    shared = pd.Index([_bc(1), _bc(2)])
    a = {"ECM": Library("ECM", shared, genes, integer_counts(np.array([[1, 0], [0, 1]]), "a"))}
    b = {
        "B_ECM": Library("B_ECM", shared, genes, integer_counts(np.array([[1, 0], [0, 1]]), "b")),
        "B_PCL": Library("B_PCL", shared, genes, integer_counts(np.array([[2, 0], [0, 1]]), "b")),
    }
    table = match_matrices(a, b, {"ECM": "ECM"}, {"B_ECM": "ECM", "B_PCL": "PCL"})
    assert (table["n_cells_intersect"] == 2).all()  # a recurring barcode is compared, not de-duplicated
    assert table.set_index("library_b")["identical_on_intersection"].to_dict() == {"B_ECM": True, "B_PCL": False}


def test_superset_barcodes_are_identical_on_intersection_only():
    a = _deposit()
    b = {}
    for k, lib in a.items():
        extra = integer_counts(np.ones((2, len(lib.genes)), int), k)
        bcs = lib.barcodes.append(pd.Index([_bc(90000), _bc(90001)]))
        b[f"B_{k}"] = Library(f"B_{k}", bcs, lib.genes, sparse.vstack([lib.x, extra]).tocsr())
    table = match_matrices(a, b, _cond(a), {f"B_{k}": k for k in a})
    diag = table[table["same_condition_label"]]
    assert diag["identical_on_intersection"].all() and not diag["identical_modulo_zero_genes"].any()
    assert (diag["n_cells_only_b"] == 2).all() and (diag["n_cells_only_a"] == 0).all()
    assert identity_outcome(table) == "partial_overlap"


def test_nonzero_gene_in_one_deposit_only():
    a = _deposit()
    b = {}
    for k, lib in a.items():
        x = sparse.hstack([lib.x, integer_counts(np.ones((len(lib.barcodes), 1), int), k)]).tocsr()
        b[f"B_{k}"] = Library(f"B_{k}", lib.barcodes, lib.genes.append(pd.Index(["Extra"])), x)
    table = match_matrices(a, b, _cond(a), {f"B_{k}": k for k in a})
    diag = table[table["same_condition_label"]]
    assert diag["identical_on_intersection"].all() and (diag["umi_genes_only_b"] > 0).all()
    assert identity_outcome(table) == "one_sided_nonzero_genes"


def test_float_or_negative_counts_refuse():
    with pytest.raises(ValueError, match="non-integer"):
        integer_counts(np.array([[1.0, 0.5]]), "f")
    with pytest.raises(ValueError, match="non-finite"):
        integer_counts(np.array([[1.0, np.nan]]), "f")
    with pytest.raises(ValueError, match="negative"):
        integer_counts(np.array([[1, -1]]), "f")
    assert integer_counts(np.array([[1.0, 2.0]]), "f").dtype == np.int64


def test_outcome_without_shared_cells_or_genes():
    genes_a, genes_b = pd.Index(["A"]), pd.Index(["B"])
    one = integer_counts(np.ones((1, 1), int), "x")
    a = {"a": Library("a", pd.Index([_bc(1)]), genes_a, one)}
    b = {"b": Library("b", pd.Index([_bc(1)]), genes_b, one)}
    assert identity_outcome(match_matrices(a, b, {"a": "x"}, {"b": "x"})) == "no_shared_genes"
    c = {"c": Library("c", pd.Index([_bc(2)]), genes_a, one)}
    assert identity_outcome(match_matrices(a, c, {"a": "x"}, {"c": "x"})) == "no_overlap"


# ---------------------------------------------------------------- age audit


T5_COLS = ("Ns 1wk ECM", "Ns 1wk ECM Old", "Ns 1wk Saline", "Ns 1wk Saline Old")
T2_COUNTS = (977, 1500, 800, 1909)  # young ECM, old ECM, young Saline, old Saline


def _soft(gsms=("GSM1", "GSM2", "GSM3", "GSM4")) -> pd.DataFrame:
    ages = {"GSM1": "6 wk", "GSM2": "104 wk", "GSM3": "6 wk", "GSM4": "104 wk"}
    text = "".join(
        f"^SAMPLE = {g}\n!Sample_title = CD45e_{g}\n!Sample_characteristics_ch1 = tissue: muscle\n"
        f"!Sample_characteristics_ch1 = age: {ages[g]}\n"
        for g in gsms
    )
    return parse_soft(text)


def _t5(*counts: float) -> pd.Series:
    return pd.Series(dict(zip(T5_COLS, counts, strict=True)), dtype=float)


def _age_inputs():
    """Two conditions, each with one young (6 wk) and one old (104 wk) CD45 library."""
    libraries = {}
    for gsm, (cond, age, col) in {
        "GSM1": ("ECM", "6wk", T5_COLS[0]),
        "GSM2": ("ECM", "104 wk", T5_COLS[1]),
        "GSM3": ("Saline", "6wk", T5_COLS[2]),
        "GSM4": ("Saline", "104 wk", T5_COLS[3]),
    }.items():
        lib_set = "CD45_young" if age == "6wk" else "CD45_old"
        libraries[gsm] = {
            "library_set": lib_set,
            "condition": cond,
            "table2": {"age": age, "condition": "Naïve" if cond == "Naive" else cond},
            "table5": col,
        }
    t2 = pd.DataFrame(
        {
            "Time of harvest": ["1wk"] * 4 + ["6wk"],
            "Age of animal": ["6wk", "104 wk", "6wk", "104 wk", "6wk"],
            "Condition": ["ECM", "ECM", "Saline", "Saline", "ECM"],
            "Cell Isolation": ["CD45 enriched"] * 5,
            "Cell number after cleaning": [*T2_COUNTS, 5],
        }
    )
    t5 = _t5(900, 1500, 800, 1900)
    pre = {"GSM1": 904, "GSM2": 1600, "GSM3": 850, "GSM4": 2000}
    post = {"GSM1": 880, "GSM2": 1550, "GSM3": 820, "GSM4": 1950}
    return libraries, _soft(), pre, post, t2, t5


def _audit(libraries, soft, pre, post, t2, t5):
    return age_audit(libraries, soft, pre, post, t2, t5, table2_harvest="1wk", table2_isolation="CD45 enriched")


def test_age_audit_feasibility_deltas_and_absent_libraries():
    libraries, soft, pre, post, t2, t5 = _age_inputs()
    res = _audit(libraries, soft, pre, post, t2, t5).set_index("gsm")
    assert soft.set_index("gsm").at["GSM2", "geo_age"] == "104 wk"
    # Monotone QC: Table 2 reports 977 cells for a library deposited with 904 before QC -> infeasible.
    assert res.at["GSM1", "table2_cells"] == 977 and not res.at["GSM1", "table2_le_pre_qc"]
    assert res.at["GSM1", "table5_le_pre_qc"] and res.at["GSM1", "classification"] == "matches_table5_only"
    assert res.at["GSM1", "opposite_age_gsm"] == "GSM2" and res.at["GSM1", "table2_opposite_age_cells"] == 1500
    assert not res.at["GSM1", "table2_opposite_age_le_pre_qc"]  # 1,500 > 904
    assert res.at["GSM4", "delta_table5_minus_table2"] == -9  # 1,900 vs 1,909
    assert res.at["GSM4", "classification"] == "matches_both"
    assert res.at["GSM4", "delta_pre_qc_minus_table2"] == 91
    assert res["n_barcodes_unique"].isna().all()
    assert set(res["table2_vs_table5"]) == {"neither"}

    absent = _audit(libraries, soft, pre, post, t2, t5.drop("Ns 1wk Saline Old")).set_index("gsm")
    assert not absent.at["GSM4", "in_table5"] and np.isnan(absent.at["GSM4", "table5_cells"])  # never 0
    assert absent.at["GSM4", "classification"] == "matches_table2_only"
    assert absent.at["GSM4", "table2_vs_table5"] == "unavailable"


@pytest.mark.parametrize(
    "t5, per_condition, overall",
    [
        ((977, 1500, 800, 1909), {"ECM": "consistent", "Saline": "consistent"}, "consistent"),
        ((1500, 977, 1909, 800), {"ECM": "reversed", "Saline": "reversed"}, "complete_reversal"),
        ((1500, 977, 800, 1909), {"ECM": "reversed", "Saline": "consistent"}, "partial_reversal"),
        ((977, 1500, 1909, 5), {"ECM": "consistent", "Saline": "partially_reversed"}, "partial_reversal"),
    ],
    ids=["consistent", "complete_reversal", "one_condition_reversed", "one_count_reversed"],
)
def test_table2_vs_table5_same_and_opposite_age(t5, per_condition, overall):
    libraries, soft, pre, post, t2, _ = _age_inputs()
    res = _audit(libraries, soft, pre, post, t2, _t5(*t5))
    assert res.groupby("condition")["table2_vs_table5"].first().to_dict() == per_condition
    assert tables_age_relation(res) == overall
    young = res.set_index("gsm").loc["GSM1"]
    assert young["table2_eq_table5_same_age"] == (t5[0] == T2_COUNTS[0])
    assert young["table2_eq_table5_opposite_age"] == (T2_COUNTS[0] == t5[1])
    assert young["table5_opposite_age_cells"] == t5[1]


def test_relation_cannot_tell_ages_apart_on_equal_counts():
    assert _relation(5, 5, 5, 5) == "unresolved"
    assert _relation(5, 6, 7, 8) == "neither"
    assert _relation(5, np.nan, 7, 8) == "unavailable"


def test_age_audit_refusals():
    libraries, soft, pre, post, t2, t5 = _age_inputs()
    bad = copy.deepcopy(libraries)
    bad["GSM1"]["table2"]["age"] = "104 wk"
    with pytest.raises(ValueError, match="GEO age"):
        _audit(bad, soft, pre, post, t2, t5)
    with pytest.raises(KeyError, match="not in the GEO SOFT"):
        _audit(libraries, _soft(("GSM1", "GSM2", "GSM3")), pre, post, t2, t5)
    with pytest.raises(ValueError, match="lists a sample twice"):
        _audit(libraries, pd.concat([soft, soft.iloc[[0]]]), pre, post, t2, t5)
    with pytest.raises(ValueError, match="Table 2 rows match"):
        _audit(libraries, soft, pre, post, pd.concat([t2, t2.iloc[[0]]]), t5)
    with pytest.raises(ValueError, match="Table 2 has no rows"):
        _audit(libraries, soft, pre, post, t2.iloc[:0], t5)
    with pytest.raises(ValueError, match="one young and one old"):
        _audit({k: v for k, v in libraries.items() if k != "GSM4"}, soft, pre, post, t2, t5)


def test_table5_totals_sum_columns_and_refuse_total_rows_and_bad_counts():
    t5 = pd.DataFrame({"a": [1, 2], "b": [0, 5]}, index=["Macrophage", "Fibroblast"])
    assert table5_totals(t5).to_dict() == {"a": 3, "b": 5}
    for frame, match in [
        (pd.concat([t5, pd.DataFrame({"a": [3], "b": [5]}, index=["Total"])]), "total row"),
        (t5.assign(a=[1, -2]), "non-integer, negative or missing"),
        (t5.assign(a=[1.5, 2]), "non-integer, negative or missing"),
        (t5.assign(a=[1, None]), "non-integer, negative or missing"),
        (t5.iloc[:0], "no rows"),
        (pd.DataFrame([[1, 2]], columns=["a", "a"], index=["Mac"]), "duplicated library columns"),
    ]:
        with pytest.raises(ValueError, match=match):
            table5_totals(frame)


def test_barcode_join_counts_unique_ambiguous_and_unmatched():
    deposited = {"L1": pd.Index([_bc(1), _bc(2)]), "L2": pd.Index([_bc(2), _bc(3)])}
    got = barcode_join(pd.Series([_bc(1), _bc(2), _bc(9), _bc(1)]), deposited)
    assert got == {"n_barcodes_unique": 1, "n_barcodes_ambiguous": 1, "n_barcodes_unmatched": 1}
    assert all(np.isnan(v) for v in barcode_join(None, deposited).values())


# ---------------------------------------------------------------- four-library audit panels


def _panel(seed: int = 0, n_genes: int = 400) -> tuple[pd.DataFrame, pd.Series]:
    rng = np.random.default_rng(seed)
    base = pd.Series(rng.gamma(2.0, 50.0, n_genes), index=[f"G{i}" for i in range(n_genes)])
    return base, rng


def _library(base: pd.Series, rng: np.random.Generator, shift: np.ndarray | None = None) -> pd.Series:
    mu = base * (np.exp(shift) if shift is not None else 1.0)
    return pd.Series(rng.poisson(mu * 20), index=base.index)


def _naive_set(name: str = "CD45_young", seed: int = 0) -> pd.DataFrame:
    """Naive and Saline nearly equal; ECM and PCL carry large, distinct implant shifts."""
    base, rng = _panel(seed)
    n = len(base)
    shifts = {c: np.zeros(n) for c in CONDS}
    shifts["ECM"][: n // 4] = 1.5
    shifts["PCL"][n // 4 : n // 2] = -1.5
    cols = {f"{name}|{c}": _library(base, rng, shifts[c]) for c in CONDS}
    cols[f"{name}|Naive"] = _library(base, rng)
    return pd.DataFrame(cols)


def test_naive_anchor_as_deposited_rotated_and_swapped():
    counts = _naive_set()
    res = naive_anchor_audit(counts, "CD45_young", CONDS, "Naive", "Saline")
    assert res.iloc[0]["condition"] == "Saline" and res["matches_expectation"].all() and not res["tie"].any()
    assert list(res["rank"]) == [1, 2, 3]

    # Rotated labels: the near-naive library is deposited as PCL.
    rot = counts.rename(columns={"CD45_young|Saline": "CD45_young|PCL", "CD45_young|PCL": "CD45_young|Saline"})
    res = naive_anchor_audit(rot, "CD45_young", CONDS, "Naive", "Saline")
    assert res.iloc[0]["closest"] == "PCL" and not res["matches_expectation"].any()

    # Naive <-> Saline swap: the metric is symmetric, so the anchor still reports Saline closest. It cannot
    # identify this swap (ADR-0012: an anchor, never an identification).
    swap = counts.rename(columns={"CD45_young|Saline": "CD45_young|Naive", "CD45_young|Naive": "CD45_young|Saline"})
    res = naive_anchor_audit(swap, "CD45_young", CONDS, "Naive", "Saline")
    assert res.iloc[0]["closest"] == "Saline" and res["matches_expectation"].all()


def test_naive_anchor_reports_ties():
    counts = _naive_set()
    counts["CD45_young|ECM"] = counts["CD45_young|Saline"]
    res = naive_anchor_audit(counts, "CD45_young", CONDS, "Naive", "Saline")
    assert res["tie"].all() and set(res.iloc[0]["closest"].split(";")) == {"ECM", "Saline"}
    assert not res["matches_expectation"].any()


def _nine_plus_naive(seed: int = 3) -> pd.DataFrame:
    frames = [_naive_set(s, seed + i) for i, s in enumerate(("Macrophage_sorted", "CD45_young", "CD45_old"))]
    return pd.concat(frames, axis=1).drop(columns="Macrophage_sorted|Naive").dropna()


def test_subset_centred_injection_reproduces_the_six_permutation_audit_exactly():
    counts = _nine_plus_naive()
    nine = counts[[c for c in counts.columns if not c.endswith("|Naive")]]
    genes = top_variable_genes(nine, 100)
    old = diagnose_label_alignment(nine, top_var_genes=100)
    new = pd.concat(
        [
            injection_audit(counts, genes, "Macrophage_sorted", t, CONDS, (*CONDS, "Naive"), "subset")
            for t in ("CD45_young", "CD45_old")
        ]
    )
    assert len(new) == 48 and (new.groupby("target_set").size() == 24).all()
    new = new[~new["uses_naive"]]
    assert len(new) == 12
    key = ["target_set", "mapping_ref_to_target"]
    cols = [*key, "is_identity", "mean_spearman_rho", "min_spearman_rho"]
    a = old[cols].sort_values(key).reset_index(drop=True)
    b = new[cols].sort_values(key).reset_index(drop=True)
    pd.testing.assert_frame_equal(a, b)


def test_young_old_permutation_audit_is_invariant_to_swapping_the_sets():
    counts = _nine_plus_naive()
    four = (*CONDS, "Naive")
    cd45 = counts[[c for c in counts.columns if c.startswith("CD45")]]
    genes = top_variable_genes(cd45[[c for c in cd45.columns if not c.endswith("|Naive")]], 100)
    fwd = permutation_audit(cd45, genes, "CD45_young", "CD45_old", four)
    rev = permutation_audit(cd45, genes, "CD45_old", "CD45_young", four)
    assert len(fwd) == 24
    ident = fwd.loc[fwd["is_identity"], "mean_spearman_rho"].iloc[0]
    assert ident == rev.loc[rev["is_identity"], "mean_spearman_rho"].iloc[0]
    assert sorted(fwd["mean_spearman_rho"]) == sorted(rev["mean_spearman_rho"])


# ---------------------------------------------------------------- runner contracts


def test_config_contract_requires_the_provenance_block(tmp_path):
    rp = _script("run_provenance")
    cfg = load_config(DEFAULT_CONFIG)
    for key in ("gse138027", "soft", "cherry_table2", "cherry_table5", "naive", "cd45_libraries"):
        assert key in cfg["provenance"], key
    assert cfg["provenance"]["naive_expectation"] == "Saline"
    bad = copy.deepcopy(cfg)
    del bad["provenance"]
    with pytest.raises(KeyError):
        rp.provenance_input_files(bad, tmp_path, tmp_path)
    bad = copy.deepcopy(cfg)
    del bad["provenance"]["naive_expectation"]
    with pytest.raises(KeyError):
        rp.run_audits(bad, {"library_cells.csv": pd.DataFrame({"gsm": []}), "identity.csv": None}, "", tmp_path)


def _fake_inputs(cfg: dict, tmp_path: Path) -> tuple[Path, Path]:
    data, gse = tmp_path / "data", tmp_path / "data" / "GSE175889_RAW"
    gse.mkdir(parents=True)
    for gsm in cfg["provenance"]["naive"].values():
        (gse / f"{gsm}_x_Naive_counts.csv.gz").write_bytes(gsm.encode())
    return data, gse


def test_input_list_one_file_per_gsm_and_key_round_trip(tmp_path):
    rp, ci = _script("run_provenance"), _script("checksum_inputs")
    cfg = load_config(DEFAULT_CONFIG)
    data, gse = _fake_inputs(cfg, tmp_path)
    inputs = rp.provenance_input_files(cfg, data, gse)
    assert len(inputs) == 5 + 4
    for key, path in inputs.items():
        assert ci.key_to_path(key, cfg, data, gse) == path, key
    counts = "provenance/GSE138027/GSE138027_counts.csv.gz"
    assert inputs[counts] == data / counts
    gsm = cfg["provenance"]["naive"]["CD45_old"]
    (gse / f"{gsm}_duplicate_counts.csv.gz").write_bytes(b"x")
    with pytest.raises(FileNotFoundError, match="exactly 1 file"):
        rp.provenance_input_files(cfg, data, gse)
    bad = copy.deepcopy(cfg)
    bad["provenance"]["soft"] = "GSE175889_family.soft.gz"
    with pytest.raises(ValueError, match="data/provenance"):
        rp.provenance_input_files(bad, data, gse)


def test_unpinned_or_changed_inputs_refuse(tmp_path):
    rp = _script("run_provenance")
    cfg = load_config(DEFAULT_CONFIG)
    data, gse = _fake_inputs(cfg, tmp_path)
    inputs = {k: v for k, v in rp.provenance_input_files(cfg, data, gse).items() if k.startswith("GSE175889/")}
    hashes = {k: "0" * 64 for k in inputs}
    sums = tmp_path / "SHA256SUMS"
    sums.write_text("".join(f"{'0' * 64}  {p}\n" for p in list(inputs.values())[:-1]))
    with pytest.raises(SystemExit, match="not pinned"):
        rp.verify_pinned(inputs, sums, hashes)
    sums.write_text("".join(f"{'1' * 64}  {p}\n" for p in inputs.values()))
    with pytest.raises(SystemExit, match="checksum mismatch"):
        rp.verify_pinned(inputs, sums, hashes)
    sums.write_text("".join(f"{'0' * 64}  {p}\n" for p in inputs.values()))
    rp.verify_pinned(inputs, sums, hashes)


def test_cache_key_busts_on_inputs_config_and_schema():
    rp = _script("run_provenance")
    cfg = load_config(DEFAULT_CONFIG)
    hashes = {"a": "1" * 64, "b": "2" * 64}
    key = rp.cache_key(hashes, cfg)
    assert key == rp.cache_key(dict(reversed(hashes.items())), copy.deepcopy(cfg))
    assert key != rp.cache_key({**hashes, "b": "3" * 64}, cfg)
    for edit in (("provenance", "min_gated_cells", 49), ("qc", "min_genes", 1), ("seed", None, 7)):
        bad = copy.deepcopy(cfg)
        if edit[1] is None:
            bad[edit[0]] = edit[2]
        else:
            bad[edit[0]][edit[1]] = edit[2]
        assert rp.cache_key(hashes, bad) != key, edit
    rp.CACHE_SCHEMA_VERSION += 1
    assert rp.cache_key(hashes, cfg) != key


def test_manifest_allowlist_keeps_a_fast_previous_producers_files(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "run_info.json").write_text(json.dumps({"run_id": "r1"}))
    start_manifest(out, "r1")
    since = start_time()
    (out / "robustness").mkdir()
    (out / "robustness" / "audit.csv").write_text("a\n")
    record_outputs(out, out, "results", "run_all", since)
    since2 = start_time()  # same (floored) second as run_all's write
    (out / "provenance").mkdir()
    mine = out / "provenance" / "x.csv"
    mine.write_text("x\n")
    record_outputs(out, out, "results", "provenance", min(since, since2), only=[mine])
    files = {e["path"]: e["producer"] for e in load_manifest(out)["files"]}
    assert files["robustness/audit.csv"] == "run_all" and files["provenance/x.csv"] == "provenance"
    n_files = len(files)
    record_outputs(out, out, "results", "provenance", min(since, since2), only=[mine])  # rerun: still one entry
    assert len(load_manifest(out)["files"]) == n_files


# ---------------------------------------------------------------- circularity guard

FORBIDDEN_MODULES = {"fbr_meta.stats", "fbr_meta.pseudobulk", "fbr_meta.enrichment", "fbr_meta.figures"}
FORBIDDEN_PATHS = re.compile(
    r"DE_|concordance|label_scenario_summary|implant_vs_saline|meta/|numbers_for_manuscript|pseudobulk_macrophage"
)


@pytest.mark.parametrize("rel", ["src/fbr_meta/provenance.py", "scripts/run_provenance.py"])
def test_provenance_code_reads_no_de_concordance_or_scenario_outputs(rel):
    src = (ROOT / rel).read_text()
    tree = ast.parse(src)
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module)
        elif isinstance(node, ast.Import):
            imported |= {a.name for a in node.names}
    assert not imported & FORBIDDEN_MODULES, imported & FORBIDDEN_MODULES
    # Path-like literals only (docstrings and messages contain spaces).
    strings = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str)]
    assert not [s for s in strings if not re.search(r"\s", s) and FORBIDDEN_PATHS.search(s)]


def test_scenario_code_never_reads_provenance_and_annotations_never_reorder():
    for rel in ("scripts/run_all.py", "src/fbr_meta/stats.py", "src/fbr_meta/config.py", "src/fbr_meta/core.py"):
        tree = ast.parse((ROOT / rel).read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom):
                assert node.module != "fbr_meta.provenance", rel
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and not re.search(r"\s", node.value):
                assert "provenance" not in node.value, (rel, node.value)
    rp = _script("run_provenance")
    cfg = load_config(DEFAULT_CONFIG)
    ls = label_scenarios(cfg)
    perturbed = copy.deepcopy(cfg)
    perturbed["provenance"]["naive_expectation"] = "PCL"
    del perturbed["provenance"]["cd45_libraries"]
    assert label_scenarios(perturbed) == ls
    for outcome in ("diagonal_identical", "off_diagonal_identical", "partial_overlap", "no_overlap"):
        notes = rp.scenario_notes(cfg, outcome)
        assert tuple(notes["label_scenario"]) == ls.scenarios
        assert notes.loc[notes["is_primary"], "label_scenario"].tolist() == [ls.primary]
    diag = rp.scenario_notes(cfg, "diagonal_identical").set_index("label_scenario")["provenance_note"]
    other = rp.scenario_notes(cfg, "partial_overlap").set_index("label_scenario")["provenance_note"]
    assert "requires an error already present in the 2019" in diag["sorted_rotated"]
    assert "requires an error" not in other["sorted_rotated"]


# ---------------------------------------------------------------- review fixes


def test_partial_cell_overlap_with_one_sided_genes_is_partial_overlap():
    """A pair identical on its shared cells, but with cells present in only one library, does not cover."""
    a = _deposit()
    b = {}
    for k, lib in a.items():
        x = sparse.hstack([lib.x, integer_counts(np.ones((len(lib.barcodes), 1), int), k)]).tocsr()
        genes = lib.genes.append(pd.Index(["Extra"]))
        if k == "PCL":  # one extra cell in B only
            x = sparse.vstack([x, integer_counts(np.ones((1, x.shape[1]), int), k)]).tocsr()
            b[f"B_{k}"] = Library(f"B_{k}", lib.barcodes.append(pd.Index([_bc(99999)])), genes, x)
        else:
            b[f"B_{k}"] = Library(f"B_{k}", lib.barcodes, genes, x)
    table = match_matrices(a, b, _cond(a), {f"B_{k}": k for k in a})
    assert table[table["same_condition_label"]]["identical_on_intersection"].all()
    assert identity_outcome(table) == "partial_overlap"


def test_integer_counts_bounds_stored_zeros_and_exact_totals():
    with pytest.raises(ValueError, match="exactly representable int64"):
        integer_counts(np.array([[np.iinfo(np.uint64).max]], dtype=np.uint64), "u")
    with pytest.raises(ValueError, match="exactly representable int64"):
        integer_counts(np.array([[2.0**60]]), "f")
    with pytest.raises(TypeError, match="numeric"):
        integer_counts(np.array([["1"]]), "s")
    x = integer_counts(np.array([[0, 1, 0], [2, 0, 0]]), "z")
    assert x.nnz == 2 and x.dtype == np.int64
    big = sparse.csr_matrix(np.array([[2**62, 2**62, 2**62]], dtype=np.int64))
    assert total_umi(big) == 3 * 2**62  # beyond int64: exact Python integer, no wrap-around
    assert total_umi(sparse.csr_matrix((2, 2), dtype=np.int64)) == 0


def test_undefined_mismatch_serialises_empty_never_as_zero_float(tmp_path):
    one = integer_counts(np.ones((1, 1), int), "x")
    a = {"a": Library("a", pd.Index([_bc(1)]), pd.Index(["A"]), one)}
    b = {
        "b": Library("b", pd.Index([_bc(1)]), pd.Index(["A"]), one),
        "c": Library("c", pd.Index([_bc(2)]), pd.Index(["A"]), one),
    }
    table = match_matrices(a, b, {"a": "x"}, {"b": "x", "c": "y"})
    assert str(table["n_mismatch"].dtype) == "Int64"
    table.to_csv(tmp_path / "t.csv", index=False)
    text = (tmp_path / "t.csv").read_text()
    assert "0.0" not in text
    back = pd.read_csv(tmp_path / "t.csv", dtype={"n_mismatch": "Int64"})
    cn = _script("collect_numbers")
    assert [cn.rank_value(v) for v in back["n_mismatch"]] == [0, "undetermined"]


def _canonical_score(counts, ref_conds, target_conds, perm):
    """Reference implementation: target centred on the libraries a mapping uses, in canonical condition order."""
    ref = [f"R|{c}" for c in ref_conds]
    tgt = [f"T|{c}" for c in target_conds if c in perm]
    lc = log_cpm(counts[[*ref, *tgt]]).dropna()
    r = lc[ref].sub(lc[ref].mean(axis=1), axis=0)
    t = lc[tgt].sub(lc[tgt].mean(axis=1), axis=0)
    return float(np.mean([spearmanr(r[f"R|{a}"], t[f"T|{b}"])[0] for a, b in zip(ref_conds, perm, strict=True)]))


def test_subset_centring_uses_canonical_condition_order_on_tied_expression():
    four = (*CONDS, "Naive")
    rng = np.random.default_rng(23)  # tied small counts where the centring order changes Spearman rho
    cols = {f"R|{c}": rng.integers(0, 4, 12) for c in CONDS} | {f"T|{c}": rng.integers(0, 4, 12) for c in four}
    counts = pd.DataFrame(cols, index=[f"G{i}" for i in range(12)])
    res = injection_audit(counts, counts.index, "R", "T", CONDS, four, "subset").set_index("mapping_ref_to_target")
    sensitive = 0
    for perm in permutations(four, 3):
        mapping = ", ".join(f"{a}->{b}" for a, b in zip(CONDS, perm, strict=True))
        assert res.at[mapping, "mean_spearman_rho_full"] == _canonical_score(counts, CONDS, four, perm), mapping
        ordered = [c for c in four if c in perm]
        if list(perm) != ordered:
            lc = log_cpm(counts[[*(f"R|{c}" for c in CONDS), *(f"T|{c}" for c in perm)]])
            t = lc[[f"T|{c}" for c in perm]]
            t = t.sub(t.mean(axis=1), axis=0)
            r = lc[[f"R|{c}" for c in CONDS]]
            r = r.sub(r.mean(axis=1), axis=0)
            in_perm_order = np.mean([spearmanr(r[f"R|{a}"], t[f"T|{b}"])[0] for a, b in zip(CONDS, perm, strict=True)])
            sensitive += in_perm_order != res.at[mapping, "mean_spearman_rho_full"]
    assert sensitive > 0  # the fixture would catch centring in mapping order


def test_injection_audit_all_centring_and_invalid_centering():
    counts = _nine_plus_naive()
    genes = top_variable_genes(counts[[c for c in counts.columns if not c.endswith("|Naive")]], 100)
    four = (*CONDS, "Naive")
    sub = injection_audit(counts, genes, "Macrophage_sorted", "CD45_young", CONDS, four, "subset")
    full = injection_audit(counts, genes, "Macrophage_sorted", "CD45_young", CONDS, four, "all")
    assert len(full) == 24 and (full["centering"] == "all").all()
    # Every mapping uses 3 of 4 libraries, so centring on all four changes the scores.
    merged = sub.merge(full, on="mapping_ref_to_target")
    assert (merged["mean_spearman_rho_full_x"] != merged["mean_spearman_rho_full_y"]).any()
    with pytest.raises(ValueError, match="centering must be"):
        injection_audit(counts, genes, "Macrophage_sorted", "CD45_young", CONDS, four, "naive")


def test_tied_rank1_mappings_are_all_reported():
    four = (*CONDS, "Naive")
    base, rng = _panel(5, 200)
    ecm = _library(base, rng)
    lib = {
        "ECM": ecm,
        "PCL": ecm,
        "Saline": _library(base, rng, np.r_[np.ones(50), np.zeros(150)]),
        "Naive": _library(base, rng),
    }
    counts = pd.DataFrame({f"{s}|{c}": v for s in ("A", "B") for c, v in lib.items()})
    res = permutation_audit(counts, counts.index, "A", "B", four)
    top = res[res["rank"] == 1]
    assert len(top) == 2 and top["tied_rank1"].all() and not res.loc[res["rank"] > 1, "tied_rank1"].any()
    assert set(rank1_mappings(res).split(" | ")) == set(top["mapping_ref_to_target"])
    assert "ECM->ECM, PCL->PCL, Saline->Saline, Naive->Naive" in rank1_mappings(res)

    cn = _script("collect_numbers")
    n = cn.Numbers(Path("."))
    cn._ranks(n, "k", res, "src", "f")
    vals = {r["key"]: r["value"] for r in n.rows}
    assert vals["k.n_tied_rank1"] == 2 and vals["k.rank1"] == rank1_mappings(res)
    assert vals["k.identity_rank"] == "1 of 24"


def test_undefined_scores_give_missing_ranks_end_to_end(tmp_path):
    four = (*CONDS, "Naive")
    counts = _nine_plus_naive()
    genes = top_variable_genes(counts[[c for c in counts.columns if not c.endswith("|Naive")]], 100)
    # Zero gated naive cells: every mapping that uses Naive is undefined; the others keep their scores and ranks.
    zero = counts.assign(**{"CD45_young|Naive": 0})
    inj = injection_audit(zero, genes, "Macrophage_sorted", "CD45_young", CONDS, four, "subset")
    assert inj.loc[inj["uses_naive"], "rank"].isna().all() and (inj.loc[inj["uses_naive"], "n_genes"] == 0).all()
    assert inj.loc[~inj["uses_naive"], "rank"].notna().all() and len(inj) == 24
    # A gene set unavailable in the target (empty intersection) and constant profiles: every rank undetermined.
    unavailable = counts.assign(**{f"CD45_young|{c}": np.nan for c in four})
    constant = counts.assign(**{f"CD45_old|{c}": counts["CD45_old|ECM"] for c in four})
    for frame, ref, tgt in [(unavailable, "CD45_old", "CD45_young"), (constant, "CD45_young", "CD45_old")]:
        perm = permutation_audit(frame, genes, ref, tgt, four)
        assert perm["rank"].isna().all() and not perm["tied_rank1"].any()
        assert rank1_mappings(perm) == "undetermined"
        assert rank_text(perm.loc[perm["is_identity"], "rank"].iloc[0], 24) == "undetermined"
        # Through the CSV round trip and the ledger: never int(nan).
        perm.to_csv(tmp_path / "p.csv", index=False)
        cn = _script("collect_numbers")
        n = cn.Numbers(tmp_path)
        cn._ranks(n, "k", pd.read_csv(tmp_path / "p.csv"), "src", "f")
        vals = {r["key"]: r["value"] for r in n.rows}
        assert vals == {
            "k.rank1": "undetermined",
            "k.rank1_rho": "undetermined",
            "k.n_tied_rank1": 0,
            "k.identity_rank": "undetermined",
        }
    # Naive anchor with zero gated cells: no shared expressed genes, ranks missing, nothing closest.
    anchor = naive_anchor_audit(zero, "CD45_young", CONDS, "Naive", "Saline")
    assert anchor["rank"].isna().all() and (anchor["closest"] == "undetermined").all()
    assert not anchor["matches_expectation"].any() and (anchor["n_shared_genes"] == 0).all()
    assert [_script("collect_numbers").rank_value(r) for r in anchor["rank"]] == ["undetermined"] * 3


def test_naive_anchor_uses_only_its_own_libraries_and_checks_the_expectation():
    counts = _naive_set()
    other = pd.Series(np.nan, index=counts.index)
    other.iloc[:100] = 5  # another set measures fewer genes: must not shrink this set's anchor
    res = naive_anchor_audit(counts.assign(**{"Other|ECM": other}), "CD45_young", CONDS, "Naive", "Saline")
    alone = naive_anchor_audit(counts, "CD45_young", CONDS, "Naive", "Saline")
    pd.testing.assert_frame_equal(res, alone)
    with pytest.raises(ValueError, match="not one of the conditions"):
        naive_anchor_audit(counts, "CD45_young", CONDS, "Naive", "Naive")


def test_cache_key_pairs_each_hash_with_its_input():
    rp = _script("run_provenance")
    cfg = load_config(DEFAULT_CONFIG)
    h1, h2 = "1" * 64, "2" * 64
    assert rp.cache_key({"a": h1, "b": h2}, cfg) != rp.cache_key({"a": h2, "b": h1}, cfg)


def _run_info(out: Path, config: Path, hashes: dict, **changes) -> None:
    info = {"run_id": "r1", "completed": True, "config_sha256": _script("run_provenance").sha256_file(config)}
    info["input_sha256"] = dict(hashes)
    (out / "run_info.json").write_text(json.dumps(info | changes))


def test_verify_run_requires_a_completed_run_with_this_config_and_library_bytes(tmp_path):
    rp = _script("run_provenance")
    config = tmp_path / "config.yaml"
    config.write_text("x: 1\n")
    hashes = {"GSE175889/a.csv.gz": "1" * 64, "provenance/t.csv": "2" * 64}
    shared = ["GSE175889/a.csv.gz"]
    with pytest.raises(SystemExit, match="run run_all.py first"):
        rp.verify_run(tmp_path, config, hashes, shared)
    _run_info(tmp_path, config, {"GSE175889/a.csv.gz": "1" * 64})
    assert rp.verify_run(tmp_path, config, hashes, shared)["run_id"] == "r1"
    for changes, match in [
        ({"completed": False}, "not marked completed"),
        ({"config_sha256": "0" * 64}, "config_sha256 mismatch"),
        ({"input_sha256": {"GSE175889/a.csv.gz": "9" * 64}}, "differs from the bytes run_all read"),
        ({"input_sha256": {}}, "not an input of the recorded run_all run"),
    ]:
        _run_info(tmp_path, config, {"GSE175889/a.csv.gz": "1" * 64}, **changes)
        with pytest.raises(SystemExit, match=match):
            rp.verify_run(tmp_path, config, hashes, shared)


def test_checksum_merge_refuses_conflicting_pins():
    ci = _script("checksum_inputs")
    a, b = Path("/x/a"), Path("/x/b")
    assert ci.merge({a: "1"}, {b: "2"}, "m") == {a: "1", b: "2"}
    assert ci.merge({a: "1"}, {a: "1"}, "m") == {a: "1"}
    with pytest.raises(SystemExit, match="conflict with their pinned hash"):
        ci.merge({a: "1"}, {a: "2"}, "m")


def test_manifest_transitions_run_all_provenance_collect_numbers_within_one_second(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "run_info.json").write_text(json.dumps({"run_id": "r1"}))
    start_manifest(out, "r1")
    since = start_time()
    (out / "robustness").mkdir()
    (out / "robustness" / "audit.csv").write_text("a\n")
    record_outputs(out, out, "results", "run_all", since)
    (out / "provenance").mkdir()
    mine = out / "provenance" / "x.csv"
    mine.write_text("x\n")
    record_outputs(out, out, "results", "provenance", since, only=[mine])  # same floored second
    ledger = out / "numbers_for_manuscript.csv"
    ledger.write_text("key\n")
    record_outputs(out, out, "results", "collect_numbers", since, only=[ledger])  # same floored second
    files = {e["path"]: e["producer"] for e in load_manifest(out)["files"] if e["path"] != "run_info.json"}
    assert files == {
        "robustness/audit.csv": "run_all",
        "provenance/x.csv": "provenance",
        "numbers_for_manuscript.csv": "collect_numbers",
    }
    fig = out / "figures" / "f.png"
    fig.parent.mkdir()
    fig.write_bytes(b"png")
    record_outputs(out, out, "results", "make_figures", since, only=[fig])  # same floored second
    files = {e["path"]: e["producer"] for e in load_manifest(out)["files"]}
    assert files["numbers_for_manuscript.csv"] == "collect_numbers" and files["figures/f.png"] == "make_figures"
    # Every producer sharing results_v3/ with an earlier one really passes an allowlist.
    for script in ("collect_numbers", "run_provenance", "make_figures"):
        tree = ast.parse((ROOT / "scripts" / f"{script}.py").read_text())
        calls = [c for c in ast.walk(tree) if isinstance(c, ast.Call) and getattr(c.func, "id", "") == "record_outputs"]
        assert calls and all(any(k.arg == "only" for k in c.keywords) for c in calls), script


def _prov_outputs(out: Path, run_id: str = "r1") -> None:
    cn = _script("collect_numbers")
    (out / "run_info.json").write_text(json.dumps({"run_id": run_id}))
    start_manifest(out, run_id)
    since = start_time()
    (out / "provenance").mkdir()
    for f in cn.PROVENANCE_FILES:
        text = json.dumps({"run_id": run_id}) if f == "provenance_summary.json" else f"{f}\n"
        (out / "provenance" / f).write_text(text)
    record_outputs(out, out, "results", "provenance", since)


def test_provenance_current_refuses_missing_foreign_or_tampered_outputs(tmp_path):
    cn = _script("collect_numbers")
    _prov_outputs(tmp_path)
    cn.provenance_current(tmp_path)
    first = cn.PROVENANCE_FILES[0]
    (tmp_path / "provenance" / first).write_text("edited\n")
    with pytest.raises(RuntimeError, match="changed since run_provenance.py recorded it"):
        cn.provenance_current(tmp_path)
    (tmp_path / "provenance" / first).unlink()
    with pytest.raises(FileNotFoundError, match="outputs missing"):
        cn.provenance_current(tmp_path)

    other = tmp_path / "other"
    other.mkdir()
    _prov_outputs(other)
    manifest = json.loads((other / "run_manifest.json").read_text())
    for e in manifest["files"]:
        e["producer"] = "run_all"  # left over from / claimed by another producer
    (other / "run_manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(RuntimeError, match="not a provenance output of this run"):
        cn.provenance_current(other)

    stale = tmp_path / "stale"
    stale.mkdir()
    _prov_outputs(stale)
    (stale / "run_info.json").write_text(json.dumps({"run_id": "r2"}))
    start_manifest(stale, "r2")  # a new run: the old outputs are not in its manifest
    with pytest.raises(RuntimeError, match="annotates run r1, not this run r2"):
        cn.provenance_current(stale)
    (stale / "provenance" / "provenance_summary.json").write_text(json.dumps({"run_id": "r2"}))
    with pytest.raises(RuntimeError, match="not a provenance output of this run"):
        cn.provenance_current(stale)


def test_unique_keys_refuses_duplicates():
    cn = _script("collect_numbers")
    cn.unique_keys([{"key": "a"}, {"key": "b"}])
    with pytest.raises(ValueError, match="Duplicate ledger keys: \\['a'\\]"):
        cn.unique_keys([{"key": "a"}, {"key": "b"}, {"key": "a"}])


def _gse138027(tmp_path: Path, cfg: dict, metas_names=None, conditions=("ECM", "PBS", "Synthetic")):
    spec = cfg["provenance"]["gse138027"]
    names = [f"X{lib}_{_bc(10 * lib + i)}.1" for lib in (1, 2, 3) for i in range(2)]
    counts = pd.DataFrame(np.arange(12).reshape(2, 6), index=["Gene1", "Gene2"], columns=names)
    metas_names = metas_names or [n[1:].replace(".1", "-1") for n in names]
    cond = [conditions[int(n.lstrip("X").split("_")[0]) - 1] for n in metas_names]
    metas = pd.DataFrame({spec["condition_column"]: cond}, index=metas_names)
    for rel, df in ((spec["counts"], counts), (spec["metas"], metas)):
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(tmp_path / rel)
    return names


def test_read_deposit_gse138027_validates_metadata_against_counts(tmp_path):
    rp = _script("run_provenance")
    cfg = load_config(DEFAULT_CONFIG)
    names = _gse138027(tmp_path, cfg)
    libs, cond = rp.read_deposit_gse138027(cfg, tmp_path)
    assert cond == {"GSE138027:1": "ECM", "GSE138027:2": "Saline", "GSE138027:3": "PCL"}
    assert libs["GSE138027:1"].x.shape == (2, 2) and total_umi(libs["GSE138027:3"].x) == 4 + 5 + 10 + 11
    meta = [n[1:].replace(".1", "-1") for n in names]
    for metas_names, conditions, match in [
        (meta[:-1], ("ECM", "PBS", "Synthetic"), "1 count cells without metadata"),
        ([*meta, f"3_{_bc(999)}-1"], ("ECM", "PBS", "Synthetic"), "1 metadata rows without counts"),
        ([*meta, meta[0]], ("ECM", "PBS", "Synthetic"), "duplicated cells"),
        (meta, ("ECM", "PBS", "PBS"), "3 distinct conditions"),
        (meta, ("ECM", "PBS", "Other"), "expected one of"),
    ]:
        _gse138027(tmp_path, cfg, metas_names, conditions)
        with pytest.raises(ValueError, match=match):
            rp.read_deposit_gse138027(cfg, tmp_path)


def _adata(n_mac: int, n_fib: int):
    import anndata as ad

    genes = ["Adgre1", "Cd68", "Col1a1", "Pdgfra", "mt-Co1", *[f"Bg{i}" for i in range(300)]]
    rng = np.random.default_rng(0)
    rows = []
    for kind, n in (("mac", n_mac), ("fib", n_fib)):
        for _ in range(n):
            x = rng.poisson(np.linspace(0.05, 5.0, len(genes))).astype(np.float32)
            x[[0, 1] if kind == "mac" else [2, 3]] += 30
            rows.append(x)
    x = np.vstack(rows) if rows else np.zeros((0, len(genes)), np.float32)
    return ad.AnnData(
        sparse.csr_matrix(x), var=pd.DataFrame(index=genes), obs=pd.DataFrame(index=[f"c{i}" for i in range(len(x))])
    )


def test_gate_cells_counts_and_edge_cases():
    pytest.importorskip("scanpy")
    from fbr_meta.provenance import gate_cells

    cfg = {
        "qc": {"min_genes": 5, "max_pct_mt": 50},
        "markers": {"Macrophage": ["Adgre1", "Cd68"], "Fibroblast": ["Col1a1", "Pdgfra"]},
        "seed": 0,
    }
    n_pre, n_post, n_gated, summed = gate_cells(_adata(20, 15), cfg, "Macrophage")
    assert (n_pre, n_post, n_gated) == (35, 35, 20) and summed["Adgre1"] >= 20 * 30
    # No target cell: zero gated, an all-zero (not missing) profile on the measured genes.
    _, _, n_gated, summed = gate_cells(_adata(0, 15), cfg, "Macrophage")
    assert n_gated == 0 and (summed == 0).all() and len(summed) == 305
    # QC removes every cell.
    n_pre, n_post, n_gated, _ = gate_cells(
        _adata(5, 5), {**cfg, "qc": {"min_genes": 10_000, "max_pct_mt": 50}}, "Macrophage"
    )
    assert (n_pre, n_post, n_gated) == (10, 0, 0)
    with pytest.raises(ValueError, match="< 2 genes"):
        gate_cells(
            _adata(5, 5), {**cfg, "markers": {**cfg["markers"], "Macrophage": ["Adgre1", "Absent"]}}, "Macrophage"
        )


def test_heavy_no_cache_recomputes_and_leaves_the_cache_untouched(tmp_path, monkeypatch):
    rp = _script("run_provenance")
    calls = []
    identity = pd.DataFrame({"library_a": ["x"], "n_mismatch": [0], "max_abs_diff": [0]})
    monkeypatch.setattr(rp, "read_deposit_gse138027", lambda cfg, d: (calls.append("a") or {}, {}))
    monkeypatch.setattr(rp, "read_deposit_gse175889", lambda cfg, d: ({}, {}))
    monkeypatch.setattr(rp, "match_matrices", lambda *a: identity)
    pb = pd.DataFrame({"s1": [1, 2]}, index=pd.Index(["g1", "g2"], name="gene"))
    monkeypatch.setattr(rp, "pseudobulk_sets", lambda cfg, d: (pb, pd.DataFrame({"gsm": ["G"], "n": [3]})))
    cache = tmp_path / "cache" / "k"
    first = rp.heavy({}, tmp_path, tmp_path, cache)
    assert calls == ["a"] and sorted(p.name for p in cache.iterdir()) == sorted(rp.CACHED)
    stamp = {p.name: p.stat().st_mtime_ns for p in cache.iterdir()}
    hit = rp.heavy({}, tmp_path, tmp_path, cache)
    assert calls == ["a"]  # cache hit: no parse
    for f in rp.CACHED:
        pd.testing.assert_frame_equal(first[f], hit[f])
    fresh = rp.heavy({}, tmp_path, tmp_path, None)  # --no-cache
    assert calls == ["a", "a"]
    assert {p.name: p.stat().st_mtime_ns for p in cache.iterdir()} == stamp
    assert fresh["pseudobulk.csv"].equals(pb)


# ---------------------------------------------------------------- review fixes


def test_provenance_current_is_bound_to_this_run_id(tmp_path):
    """An audit recorded under run r1 is never accepted into run r2's ledger, even if run_all r2 stopped between
    writing run_info.json and starting its manifest (r1's manifest, with r1's provenance entries, still on disk)."""
    cn = _script("collect_numbers")
    _prov_outputs(tmp_path)
    (tmp_path / "run_info.json").write_text(json.dumps({"run_id": "r2"}))
    with pytest.raises(RuntimeError, match="run_manifest.json belongs to run r1, run_info.json to r2"):
        cn.provenance_current(tmp_path)
    other = tmp_path / "other"
    other.mkdir()
    _prov_outputs(other)
    # A summary claiming another run (re-recorded so the hash check alone would pass).
    since = start_time()
    (other / "provenance" / "provenance_summary.json").write_text(json.dumps({"run_id": "r0"}))
    record_outputs(other, other, "results", "provenance", since)
    with pytest.raises(RuntimeError, match="annotates run r0, not this run r1"):
        cn.provenance_current(other)


def test_table2_matched_count_must_be_a_nonnegative_integer():
    libraries, soft, pre, post, t2, t5 = _age_inputs()
    first = libraries["GSM1"]["table2"]
    row = t2.index[(t2["Age of animal"] == first["age"]) & (t2["Condition"] == first["condition"])][0]
    for bad in (-1, 2.5, float("nan"), float("inf"), "n/a"):
        t = t2.astype({"Cell number after cleaning": object}).copy()
        t.loc[row, "Cell number after cleaning"] = bad
        with pytest.raises(ValueError, match=r"GSM1: Table 2 .*not a non-negative integer"):
            _audit(libraries, soft, pre, post, t, t5)
    # A bad value in a row no library matches is not read; a library with no matching row stays missing.
    other = t2.iloc[[0]].assign(**{"Condition": "Unused", "Cell number after cleaning": -5})
    df = _audit(libraries, soft, pre, post, pd.concat([t2.drop(index=row), other]), t5)
    gsm1 = df.set_index("gsm").loc["GSM1"]
    assert not gsm1["in_table2"] and pd.isna(gsm1["table2_cells"])


def test_age_pairs_need_two_distinct_geo_ages():
    libraries, soft, pre, post, t2, t5 = _age_inputs()
    cond = libraries["GSM1"]["condition"]
    partner = next(g for g, s in libraries.items() if s["condition"] == cond and g != "GSM1")
    same = soft.copy()
    age1 = same.loc[same["gsm"] == "GSM1", "geo_age"].iloc[0]
    same.loc[same["gsm"] == partner, "geo_age"] = age1
    bad = copy.deepcopy(libraries)
    bad[partner]["table2"]["age"] = age1
    with pytest.raises(ValueError, match="share GEO age"):
        _audit(bad, same, pre, post, t2, t5)


def test_identity_counts_are_built_as_int64_without_a_float_round_trip(monkeypatch):
    import fbr_meta.provenance as pm

    big = 2**53 + 1  # not representable in float64
    it = iter([{"n_mismatch": big, "max_abs_diff": big}, {"n_mismatch": None, "max_abs_diff": None}])
    monkeypatch.setattr(pm, "compare_libraries", lambda a, b: dict(next(it)))
    df = pm.match_matrices({"a1": None, "a2": None}, {"b": None}, {"a1": "X", "a2": "Y"}, {"b": "X"})
    assert str(df["n_mismatch"].dtype) == "Int64" and df["n_mismatch"].iloc[0] == big
    assert df["max_abs_diff"].iloc[0] == big and df["n_mismatch"].isna().iloc[1]


def test_cache_key_encodes_marker_panel_order():
    rp = _script("run_provenance")
    cfg = load_config()
    hashes = {"x": "0" * 64}
    reordered = copy.deepcopy(cfg)
    reordered["markers"] = dict(reversed(list(cfg["markers"].items())))
    assert rp.cache_key(hashes, cfg) != rp.cache_key(hashes, reordered)
    assert rp.cache_key(hashes, cfg) == rp.cache_key(hashes, copy.deepcopy(cfg))


def test_write_cache_stages_privately_and_never_removes_another_writers_files(tmp_path):
    rp = _script("run_provenance")
    result = {
        "identity.csv": pd.DataFrame({"n_mismatch": [0], "max_abs_diff": [0]}),
        "library_cells.csv": pd.DataFrame({"gsm": ["G"]}),
        "pseudobulk.csv": pd.DataFrame({"s": [1]}, index=pd.Index(["g"], name="gene")),
    }
    cache = tmp_path / "k"
    foreign = tmp_path / "k.tmp"  # the old fixed staging name, e.g. a concurrent writer's
    foreign.mkdir()
    (foreign / "keep").write_text("x")
    rp.write_cache(cache, result)
    assert rp.cache_complete(cache) and (foreign / "keep").is_file()
    assert sorted(p.name for p in tmp_path.iterdir()) == ["k", "k.tmp"]  # own staging dir removed
    # A concurrent writer finished first: its complete cache is kept, our staging is discarded.
    stamp = (cache / "identity.csv").stat().st_mtime_ns
    rp.write_cache(cache, result)
    assert (cache / "identity.csv").stat().st_mtime_ns == stamp
    assert sorted(p.name for p in tmp_path.iterdir()) == ["k", "k.tmp"]
    # An incomplete cache is replaced.
    (cache / "library_cells.csv").unlink()
    rp.write_cache(cache, result)
    assert rp.cache_complete(cache)


def test_scenario_note_role_follows_is_primary():
    rp = _script("run_provenance")
    cfg = load_config()
    notes = rp.scenario_notes(cfg, "diagonal_identical").set_index("label_scenario")
    assert notes.loc[notes["is_primary"], "provenance_note"].str.startswith("Primary Label Scenario: ").all()
    assert notes.loc[~notes["is_primary"], "provenance_note"].str.startswith("Sensitivity: ").all()
    moved = copy.deepcopy(cfg)
    other = next(s for s in notes.index if not notes.at[s, "is_primary"])
    moved["gse175889"]["primary_label_scenario"] = other
    m = rp.scenario_notes(moved, "diagonal_identical").set_index("label_scenario")
    assert m.at[other, "is_primary"] and m.at[other, "provenance_note"].startswith("Primary Label Scenario: ")
    assert m.at["as_deposited", "provenance_note"].startswith("Sensitivity: ")


def test_pseudobulk_sets_records_zero_when_qc_removes_a_whole_condition(monkeypatch):
    import anndata as ad

    import fbr_meta.core as core
    import fbr_meta.loaders as loaders

    rp = _script("run_provenance")
    genes = ["g1", "g2"]

    def raw(samples):
        conds = [c for c in samples for _ in range(3)]
        a = ad.AnnData(np.ones((len(conds), 2)), obs=pd.DataFrame({"condition": conds}), var=pd.DataFrame(index=genes))
        a.obs_names = [f"c{i}" for i in range(len(conds))]
        a.layers["counts"] = a.X.copy()
        return a

    def preprocess(a, cfg):  # QC drops every "B" cell
        return a[a.obs["condition"] != "B"].copy()

    def annotate(a, markers, seed):
        a.obs["cell_type"] = "Macrophage"

    monkeypatch.setattr(loaders, "load_gse175889_dataset", lambda d, samples: raw(samples))
    monkeypatch.setattr(loaders, "load_gse175889_sample", lambda d, gsm, cond: None)
    monkeypatch.setattr(core, "preprocess", preprocess)
    monkeypatch.setattr(core, "annotate", annotate)
    monkeypatch.setattr(rp, "gate_cells", lambda a, cfg, target: (5, 4, 3, pd.Series([1, 1], index=genes)))
    cfg = {
        "seed": 0,
        "markers": {},
        "gse175889": {
            "datasets": {"S": {"target": "Macrophage", "samples": {"A": "GSM_A", "B": "GSM_B"}}},
            "fibroblast_6wk": {"name": "F6", "samples": {"A": "GSM_FA"}},
        },
        "provenance": {"naive_condition": "Naive", "naive": {"S": "GSM_N"}},
    }
    pb, cells = rp.pseudobulk_sets(cfg, Path("."))
    b = cells.set_index("gsm").loc["GSM_B"]
    assert (b["n_cells_pre_qc"], b["n_cells_post_qc"], b["n_gated"]) == (3, 0, 0)
    assert pb["S|B"].tolist() == [0, 0] and pb["S|A"].tolist() == [3, 3]
