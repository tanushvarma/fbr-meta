"""Provenance Audit of the GSE175889 deposit (ADR-0012): pure functions, no pipeline outputs.

Three independent checks. None of them reads DE, concordance or Label Scenario outputs, and their results only
annotate the Label Scenarios (they never select, reorder or relabel one):

- :func:`match_matrices`: Cross-Deposit Identity, a label-blind library-by-library comparison of two count deposits
  (GSE138027 vs ``Macrophage_sorted``), on barcodes normalised to their ACGT core and verbatim gene names.
- :func:`age_audit`: per CD45-enriched library, the GEO ``age:`` characteristic against the cell counts Cherry et al.
  report in Supplementary Tables 2 and 5, with QC-feasibility flags (a table cannot report more cells than the
  deposit holds before QC).
- :func:`naive_anchor_audit`, :func:`injection_audit` and :func:`permutation_audit`: the four-library audit panels
  (a library set's three implant / saline libraries plus its naive library) on pseudobulk log-CPM, the same profile
  construction as :func:`fbr_meta.stats.diagnose_label_alignment`.
"""

from __future__ import annotations

import logging
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import permutations
from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import pearsonr, spearmanr

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------- count deposits


@dataclass(frozen=True)
class Library:
    """One physical library: cells x genes integer counts with ACGT-core barcodes and verbatim gene names."""

    name: str
    barcodes: pd.Index
    genes: pd.Index
    x: sparse.csr_matrix  # cells x genes, int64

    def __post_init__(self) -> None:
        if self.x.shape != (len(self.barcodes), len(self.genes)):
            raise ValueError(f"{self.name}: matrix {self.x.shape} != ({len(self.barcodes)}, {len(self.genes)})")
        if self.barcodes.has_duplicates:
            dup = self.barcodes[self.barcodes.duplicated()][:3].tolist()
            raise ValueError(f"{self.name}: barcodes not unique within the library (e.g. {dup})")


def integer_counts(values: np.ndarray, what: str) -> sparse.csr_matrix:
    """``values`` as sparse int64 (explicit zeros eliminated) after checking they are finite, non-negative integers
    that fit in int64 (never rounds, never wraps)."""
    arr = np.asarray(values)
    if arr.dtype.kind not in "iuf":
        raise TypeError(f"{what}: counts must be numeric, got {arr.dtype}")
    if arr.dtype.kind == "f":
        if not np.isfinite(arr).all():
            raise ValueError(f"{what}: non-finite counts")
        if (arr != np.round(arr)).any():
            raise ValueError(f"{what}: non-integer counts (normalised data, not raw UMIs)")
    if (arr < 0).any():
        raise ValueError(f"{what}: negative counts")
    # float64 holds integers exactly only up to 2**53; unsigned and wide floats must also fit in int64.
    limit = 2**53 if arr.dtype.kind == "f" else np.iinfo(np.int64).max
    if arr.size and arr.max() > limit:
        raise ValueError(f"{what}: count {arr.max()} exceeds the exactly representable int64 range")
    x = sparse.csr_matrix(arr.astype(np.int64))
    x.eliminate_zeros()
    return x


def total_umi(x: sparse.spmatrix) -> int:
    """Exact sum of non-negative int64 counts: accumulates in int64 when the bound nnz * max cannot overflow,
    otherwise in Python integers."""
    data = sparse.csr_matrix(x).data
    if data.size == 0:
        return 0
    if int(data.max()) * data.size < np.iinfo(np.int64).max:
        return int(data.sum(dtype=np.int64))
    return sum(int(v) for v in data)


def core_barcodes(names: Sequence[str], regex: str, what: str) -> pd.Index:
    """The ACGT core captured by ``regex`` (group 1) of every cell name; any name that does not match raises."""
    pat = re.compile(regex)
    out = []
    for name in names:
        m = pat.search(str(name))
        if m is None or not re.fullmatch("[ACGT]+", m.group(1)):
            raise ValueError(f"{what}: cell name {name!r} has no ACGT barcode matching {regex!r}")
        out.append(m.group(1))
    return pd.Index(out, dtype=str)


def split_by_library(names: Sequence[str], regex: str) -> dict[str, np.ndarray]:
    """Column positions per library id (group 1 of ``regex``), in first-seen order."""
    pat = re.compile(regex)
    ids = []
    for name in names:
        m = pat.search(str(name))
        if m is None:
            raise ValueError(f"cell name {name!r} carries no library id matching {regex!r}")
        ids.append(m.group(1))
    codes, uniques = pd.factorize(pd.Index(ids))
    return {str(u): np.flatnonzero(codes == i) for i, u in enumerate(uniques)}


def unique_genes(lib: Library) -> tuple[Library, list[str]]:
    """``lib`` without duplicate gene names. A duplicated name refuses if ANY of its copies carries counts (neither
    copy can be chosen or summed without inventing a gene the deposit does not have); names whose copies are all zero
    are dropped entirely and returned for logging."""
    dup_mask = lib.genes.duplicated(keep=False)
    if not dup_mask.any():
        return lib, []
    col_nnz = np.asarray((lib.x != 0).sum(axis=0)).ravel()
    expressed = sorted(set(lib.genes[dup_mask & (col_nnz > 0)]))
    if expressed:
        raise ValueError(f"{lib.name}: duplicate gene names with counts in at least one copy: {expressed[:5]}")
    dropped = sorted(set(lib.genes[dup_mask]))
    logger.info("%s: dropped %d all-zero duplicated gene names", lib.name, len(dropped))
    keep = ~dup_mask
    return Library(lib.name, lib.barcodes, lib.genes[keep], sparse.csr_matrix(lib.x[:, keep])), dropped


def compare_libraries(a: Library, b: Library) -> dict[str, Any]:
    """Cell-for-cell comparison of two libraries on shared barcodes and shared gene names. ``n_genes_{a,b}`` and
    ``identical_exact_shape`` use the deposited dimensions (before all-zero duplicated names are dropped)."""
    n_genes_a, n_genes_b = len(a.genes), len(b.genes)
    a, _ = unique_genes(a)
    b, _ = unique_genes(b)
    genes = a.genes.intersection(b.genes, sort=False)
    cells = a.barcodes.intersection(b.barcodes, sort=False)
    a_only_g, b_only_g = a.genes.difference(b.genes), b.genes.difference(a.genes)

    total = total_umi

    def cols(lib: Library, names: pd.Index) -> sparse.csr_matrix:
        return lib.x[:, lib.genes.get_indexer(names)]

    a_only_umi, b_only_umi = total(cols(a, a_only_g)), total(cols(b, b_only_g))
    row = {
        "library_a": a.name,
        "library_b": b.name,
        "n_cells_a": len(a.barcodes),
        "n_cells_b": len(b.barcodes),
        "n_cells_intersect": len(cells),
        "n_cells_only_a": len(a.barcodes) - len(cells),
        "n_cells_only_b": len(b.barcodes) - len(cells),
        "n_genes_a": n_genes_a,
        "n_genes_b": n_genes_b,
        "n_genes_intersect": len(genes),
        "umi_genes_only_a": a_only_umi,
        "umi_genes_only_b": b_only_umi,
        "nnz_a": int(a.x.nnz),
        "nnz_b": int(b.x.nnz),
        "total_umi_a": total(a.x),
        "total_umi_b": total(b.x),
    }
    if len(cells) and len(genes):
        sa = a.x[a.barcodes.get_indexer(cells)][:, a.genes.get_indexer(genes)]
        sb = b.x[b.barcodes.get_indexer(cells)][:, b.genes.get_indexer(genes)]
        diff = (sa - sb).tocsr()
        diff.eliminate_zeros()
        n_mismatch, max_abs = int(diff.nnz), int(abs(diff).max()) if diff.nnz else 0
    else:
        n_mismatch, max_abs = None, None  # undefined: serialised as empty, never as 0 or 0.0
    same = bool(len(cells) and len(genes) and n_mismatch == 0)
    modulo_zero = same and row["n_cells_only_a"] == 0 and row["n_cells_only_b"] == 0 and a_only_umi == b_only_umi == 0
    exact = modulo_zero and len(genes) == n_genes_a == n_genes_b
    row.update(
        {
            "n_mismatch": n_mismatch,
            "max_abs_diff": max_abs,
            "identical_exact_shape": exact,
            "identical_modulo_zero_genes": modulo_zero,
            "identical_on_intersection": same,
        }
    )
    return row


def match_matrices(
    a_libs: Mapping[str, Library],
    b_libs: Mapping[str, Library],
    a_condition: Mapping[str, str],
    b_condition: Mapping[str, str],
) -> pd.DataFrame:
    """Every library of deposit A against every library of deposit B (label-blind: all pairs are compared, the
    deposited conditions are only reported). ``*_condition``: library name -> deposited condition."""
    rows = []
    for an, a in a_libs.items():
        for bn, b in b_libs.items():
            row = compare_libraries(a, b)
            row["condition_a"], row["condition_b"] = a_condition[an], b_condition[bn]
            row["same_condition_label"] = a_condition[an] == b_condition[bn]
            rows.append(row)
    df = pd.DataFrame(rows)
    for col in ("n_mismatch", "max_abs_diff"):
        # Straight from the Python ints / None: never through float64 (exact above 2**53).
        df[col] = pd.array([r[col] for r in rows], dtype="Int64")
    return df


def identity_outcome(table: pd.DataFrame) -> str:
    """One word for the 3x3 result (defines the scenario annotation; ADR-0012).

    ``diagonal_identical``: every library is identical (modulo all-zero genes) to exactly one library of the other
    deposit, and always to the one with the same condition label. ``off_diagonal_identical``: a one-to-one identity,
    but across different labels. ``one_sided_nonzero_genes``: every library is identical to exactly one other on the
    shared cells and genes with no cell present in only one of the pair, but genes present in only one deposit carry
    counts. ``partial_overlap``: shared cells,
    but no such one-to-one identity (count mismatches, or cells present in only one deposit). ``no_shared_genes``: gene
    names do not intersect (incompatible identifiers). ``no_overlap``: no shared barcodes in any pair."""
    if (table["n_genes_intersect"] == 0).all():
        return "no_shared_genes"
    if (table["n_cells_intersect"] == 0).all():
        return "no_overlap"
    ident = table[table["identical_modulo_zero_genes"]]
    one_to_one = (
        ident["library_a"].is_unique
        and ident["library_b"].is_unique
        and set(ident["library_a"]) == set(table["library_a"])
        and set(ident["library_b"]) == set(table["library_b"])
    )
    if one_to_one:
        return "diagonal_identical" if ident["same_condition_label"].all() else "off_diagonal_identical"
    inter = table[table["identical_on_intersection"] & (table["n_cells_only_a"] == 0) & (table["n_cells_only_b"] == 0)]
    covers = (
        inter["library_a"].is_unique
        and inter["library_b"].is_unique
        and set(inter["library_a"]) == set(table["library_a"])
        and set(inter["library_b"]) == set(table["library_b"])
    )
    if covers and ((inter["umi_genes_only_a"] > 0) | (inter["umi_genes_only_b"] > 0)).any():
        return "one_sided_nonzero_genes"
    return "partial_overlap"


# ---------------------------------------------------------------- age audit


def parse_soft(text: str) -> pd.DataFrame:
    """GSM accession, title and ``age:`` characteristic of every sample in a GEO SOFT family file."""
    rows, cur = [], None
    for line in text.splitlines():
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=", 1)[1].strip(), "title": None, "geo_age": None}
            rows.append(cur)
        elif cur is not None and line.startswith("!Sample_title"):
            cur["title"] = line.split("=", 1)[1].strip()
        elif cur is not None and line.startswith("!Sample_characteristics_ch1"):
            val = line.split("=", 1)[1].strip()
            if val.lower().startswith("age:"):
                cur["geo_age"] = val.split(":", 1)[1].strip()
    return pd.DataFrame(rows, columns=["gsm", "title", "geo_age"])


def normalise_age(age: str) -> str:
    """'104 wk' / '104wk' -> '104wk' (GEO and Table 2 space the unit differently)."""
    return re.sub(r"\s+", "", str(age)).lower()


def barcode_join(table_barcodes: pd.Series | None, deposited: Mapping[str, pd.Index]) -> dict[str, float]:
    """Join a table's per-cell barcodes to the deposited libraries: unique (one library), ambiguous (several),
    unmatched (none). ``None`` (the table has no barcodes) gives NaN counts. Decisive for consistency between the GEO
    deposit and the table, not for the physical age of the mice."""
    if table_barcodes is None:
        return {"n_barcodes_unique": np.nan, "n_barcodes_ambiguous": np.nan, "n_barcodes_unmatched": np.nan}
    hits = pd.Series(0, index=pd.Index(table_barcodes.astype(str)).unique())
    for bcs in deposited.values():
        hits[hits.index.isin(bcs)] += 1
    return {
        "n_barcodes_unique": int((hits == 1).sum()),
        "n_barcodes_ambiguous": int((hits > 1).sum()),
        "n_barcodes_unmatched": int((hits == 0).sum()),
    }


def table5_totals(table5: pd.DataFrame) -> pd.Series:
    """Per-library cell totals of Cherry Supplementary Table 5 (cluster x library counts): column sums after checking
    every cell is a finite non-negative integer and no row is a total row (which would double-count)."""
    if table5.empty:
        raise ValueError("Table 5 has no rows")
    vals = table5.apply(pd.to_numeric, errors="coerce")
    bad = vals.isna() | (vals < 0) | (vals != vals.round())
    if bad.to_numpy().any():
        raise ValueError(f"Table 5: non-integer, negative or missing counts in {list(vals.columns[bad.any()])[:5]}")
    labels = pd.Index(table5.index.astype(str)).str.strip().str.lower()
    if labels.str.contains("total").any() or labels.str.fullmatch("sum|all").any():
        raise ValueError(f"Table 5 has a total row ({list(table5.index[labels.str.contains('total|^sum$|^all$')])})")
    if table5.columns.has_duplicates:
        raise ValueError("Table 5 has duplicated library columns")
    return vals.astype(np.int64).sum(axis=0)


def _table2_count(t2: pd.DataFrame, age: str, condition: str, harvest: str, isolation: str, gsm: str) -> float:
    hit = t2[(t2["_age"] == normalise_age(age)) & (t2["_cond"] == str(condition)) & (t2["_harvest"] == harvest)]
    hit = hit[hit["_iso"] == isolation]
    if len(hit) > 1:
        raise ValueError(f"{gsm}: {len(hit)} Table 2 rows match age {age!r}, condition {condition!r}")
    if not len(hit):
        return np.nan  # absent from Table 2: missing, never 0
    raw = hit["Cell number after cleaning"].iloc[0]
    val = pd.to_numeric(pd.Series([raw]), errors="coerce").iloc[0]
    if pd.isna(val) or not np.isfinite(val) or val < 0 or val != round(val):
        raise ValueError(f"{gsm}: Table 2 'Cell number after cleaning' is not a non-negative integer: {raw!r}")
    return float(val)


def _relation(t2_self: float, t5_self: float, t2_other: float, t5_other: float) -> str:
    """Table 2 against Table 5 for one condition's young/old pair: ``consistent`` (both same-age counts agree, and
    not both opposite-age ones), ``reversed`` (both opposite-age counts agree, and not both same-age ones),
    ``partially_reversed`` (exactly one opposite-age count agrees and no same-age one), ``unresolved`` (equal counts
    across ages, so same- and opposite-age agreement cannot be told apart), ``neither`` or ``unavailable``."""
    vals = (t2_self, t5_self, t2_other, t5_other)
    if any(pd.isna(v) for v in vals):
        return "unavailable"
    same = (t2_self == t5_self) + (t2_other == t5_other)
    opp = (t2_self == t5_other) + (t2_other == t5_self)
    if same == 2 and opp == 2:
        return "unresolved"
    if same == 2:
        return "consistent"
    if opp == 2:
        return "reversed"
    if opp == 1 and same == 0:
        return "partially_reversed"
    return "neither"


def tables_age_relation(ages: pd.DataFrame) -> str:
    """Overall Table 2 vs Table 5 relation across conditions: ``complete_reversal`` (every condition reversed),
    ``partial_reversal`` (some reversed or partially reversed), ``consistent`` (every condition consistent),
    otherwise ``inconsistent``. Consistency between the tables (or with the deposit) says nothing about the physical
    age of the mice (ADR-0012)."""
    rel = ages.drop_duplicates("condition")["table2_vs_table5"]
    if (rel == "reversed").all():
        return "complete_reversal"
    if rel.isin(["reversed", "partially_reversed"]).any():
        return "partial_reversal"
    if (rel == "consistent").all():
        return "consistent"
    return "inconsistent"


def age_audit(
    libraries: Mapping[str, Mapping[str, Any]],
    soft: pd.DataFrame,
    pre_qc: Mapping[str, int],
    post_qc: Mapping[str, int],
    table2: pd.DataFrame,
    table5: pd.Series,
    *,
    table2_harvest: str,
    table2_isolation: str,
) -> pd.DataFrame:
    """One row per CD45 library (``libraries``: GSM -> {library_set, condition, table2: {age, condition}, table5}).

    ``table2``: Cherry Supplementary Table 2 as read (columns "Time of harvest", "Age of animal", "Condition",
    "Cell Isolation", "Cell number after cleaning"); ``table5``: per-library cell totals of Supplementary Table 5
    (:func:`table5_totals`). A library absent from a table gets NaN and ``in_table*`` False, never 0. A table count is
    QC-feasible when it does not exceed the deposited pre-QC cell count.

    Every condition must have exactly two libraries (one per age). Each row also carries the opposite-age library's
    Table 2 and Table 5 counts, their feasibility against this library's deposit, and ``table2_vs_table5``
    (:func:`_relation`): whether the two tables attribute the same counts to the same age or to the opposite one."""
    ages = soft.set_index("gsm")
    if ages.index.has_duplicates:
        raise ValueError(f"GEO SOFT lists a sample twice: {sorted(set(ages.index[ages.index.duplicated()]))}")
    if table2.empty:
        raise ValueError("Table 2 has no rows")
    t2 = table2.assign(
        _age=table2["Age of animal"].map(normalise_age),
        _harvest=table2["Time of harvest"].astype(str).str.strip(),
        _iso=table2["Cell Isolation"].astype(str).str.strip(),
        _cond=table2["Condition"].astype(str).str.strip(),
    )
    by_cond: dict[str, list[str]] = {}
    for gsm, spec in libraries.items():
        by_cond.setdefault(spec["condition"], []).append(gsm)
    for cond, gsms in by_cond.items():
        if len(gsms) != 2:
            raise ValueError(f"condition {cond!r}: expected one young and one old library, got {gsms}")
    counts = {}
    for cond, gsms in by_cond.items():
        missing = [g for g in gsms if g not in ages.index]
        if missing:
            raise KeyError(f"{missing[0]} not in the GEO SOFT family file")
        pair_ages = {normalise_age(ages.at[g, "geo_age"]) for g in gsms}
        if len(pair_ages) != 2:
            raise ValueError(f"condition {cond!r}: {gsms} share GEO age {sorted(pair_ages)}; need one young, one old")
    for gsm, spec in libraries.items():
        if gsm not in ages.index:
            raise KeyError(f"{gsm} not in the GEO SOFT family file")
        want = spec["table2"]
        geo_age = ages.at[gsm, "geo_age"]
        if normalise_age(want["age"]) != normalise_age(geo_age):
            raise ValueError(f"{gsm}: configured Table 2 age {want['age']!r} != GEO age {geo_age!r}")
        n2 = _table2_count(t2, want["age"], want["condition"], table2_harvest, table2_isolation, gsm)
        n5 = float(table5[spec["table5"]]) if spec["table5"] in table5.index else np.nan
        counts[gsm] = (n2, n5)
    rows = []
    for gsm, spec in libraries.items():
        other = next(o for o in by_cond[spec["condition"]] if o != gsm)
        (n2, n5), (o2, o5) = counts[gsm], counts[other]
        pre, post = int(pre_qc[gsm]), int(post_qc[gsm])
        ok2, ok5 = bool(n2 <= pre), bool(n5 <= pre)  # False for NaN (absent)
        cls = {(True, True): "matches_both", (True, False): "matches_table2_only"}.get((ok2, ok5))
        cls = cls or ("matches_table5_only" if ok5 else "matches_neither")
        rows.append(
            {
                "gsm": gsm,
                "title": ages.at[gsm, "title"],
                "library_set": spec["library_set"],
                "condition": spec["condition"],
                "geo_age": ages.at[gsm, "geo_age"],
                "n_cells_pre_qc": pre,
                "n_cells_post_qc": post,
                "in_table2": not np.isnan(n2),
                "table2_cells": n2,
                "in_table5": not np.isnan(n5),
                "table5_column": spec["table5"],
                "table5_cells": n5,
                "delta_pre_qc_minus_table2": pre - n2,
                "delta_pre_qc_minus_table5": pre - n5,
                "delta_post_qc_minus_table2": post - n2,
                "delta_post_qc_minus_table5": post - n5,
                "delta_table5_minus_table2": n5 - n2,
                "table2_le_pre_qc": ok2,
                "table5_le_pre_qc": ok5,
                "classification": cls,
                "opposite_age_gsm": other,
                "table2_opposite_age_cells": o2,
                "table5_opposite_age_cells": o5,
                "table2_opposite_age_le_pre_qc": bool(o2 <= pre),
                "table5_opposite_age_le_pre_qc": bool(o5 <= pre),
                "table2_eq_table5_same_age": bool(n2 == n5),
                "table2_eq_table5_opposite_age": bool(n2 == o5),
                "table2_vs_table5": _relation(n2, n5, o2, o5),
                **barcode_join(None, {}),
                "barcode_join": "unavailable: Table 5 has cluster x library counts, no per-cell barcodes",
            }
        )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- four-library audit panels


def log_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    """Per-library log2(CPM + 1), as in :func:`fbr_meta.stats.diagnose_label_alignment`. NaN (gene unavailable in a
    library) stays NaN and does not count towards the library size."""
    return np.log2(counts.div(counts.sum(axis=0), axis=1) * 1e6 + 1.0)


def available(counts: pd.DataFrame, cols: Sequence[str]) -> pd.DataFrame:
    """``cols`` on the genes measured in every one of them (NaN = unavailable, never treated as a zero count)."""
    return counts[list(cols)].dropna().astype(np.int64)


def top_variable_genes(counts: pd.DataFrame, n: int) -> pd.Index:
    """The ``n`` genes of highest log-CPM variance across ``counts``' columns (the label audit's gene rule). Fixed
    on the label-audit libraries before any naive library is added."""
    lc = log_cpm(counts)
    return lc.var(axis=1).nlargest(min(n, len(lc))).index


def _rho(x: pd.Series, y: pd.Series) -> float:
    return float(spearmanr(x, y)[0])


def _mean_min(rhos: list[float]) -> tuple[float, float]:
    """Full-precision mean and min; NaN if any correlation is undefined (constant profile, < 2 genes)."""
    if len(rhos) == 0 or any(np.isnan(r) for r in rhos):
        return np.nan, np.nan
    return float(np.mean(rhos)), float(np.min(rhos))


def _panel(
    counts: pd.DataFrame,
    genes: pd.Index,
    ref_cols: Sequence[str],
    target_cols: Sequence[str],
    pairs: Sequence[tuple[str, str]],
) -> tuple[list[float], int]:
    """Spearman rho of every (ref, target) column pair of centred log-CPM on the ``genes`` measured in all of
    ``ref_cols`` and ``target_cols``. Each side's log-CPM uses the library sizes over ``counts``' rows (as
    :func:`fbr_meta.stats.diagnose_label_alignment`); each side is centred on its own columns, in the order given."""
    lc = log_cpm(counts[[*ref_cols, *target_cols]]).loc[genes]
    lc = lc.dropna()
    ref = lc[list(ref_cols)].sub(lc[list(ref_cols)].mean(axis=1), axis=0)
    tgt = lc[list(target_cols)].sub(lc[list(target_cols)].mean(axis=1), axis=0)
    return [_rho(ref[r], tgt[t]) if len(lc) > 1 else np.nan for r, t in pairs], len(lc)


def injection_audit(
    counts: pd.DataFrame,
    genes: pd.Index,
    ref_set: str,
    target_set: str,
    ref_conditions: Sequence[str],
    target_conditions: Sequence[str],
    centering: str,
) -> pd.DataFrame:
    """P(4,3): every injective mapping of ``ref_set``'s three conditions into ``target_set``'s four libraries.

    ``centering="subset"`` centres the target on the three libraries a mapping uses, taken in canonical
    ``target_conditions`` order (on a naive-free mapping this is exactly
    :func:`fbr_meta.stats.diagnose_label_alignment`); ``"all"`` centres it on all four. The reference set is always
    centred on its own three libraries. ``counts`` may hold NaN for genes a library does not measure: each mapping is
    scored on the ``genes`` measured in every library it centres on (``n_genes`` per row), never zero-filled."""
    if centering not in ("subset", "all"):
        raise ValueError(f"centering must be 'subset' or 'all', got {centering!r}")
    ref_cols = [f"{ref_set}|{c}" for c in ref_conditions]
    rows = []
    for perm in permutations(target_conditions, len(ref_conditions)):
        used = set(perm) if centering == "subset" else set(target_conditions)
        tgt_cols = [f"{target_set}|{c}" for c in target_conditions if c in used]
        pairs = [(f"{ref_set}|{r}", f"{target_set}|{t}") for r, t in zip(ref_conditions, perm, strict=True)]
        rhos, n_genes = _panel(counts, genes, ref_cols, tgt_cols, pairs)
        mean, low = _mean_min(rhos)
        rows.append(
            {
                "reference_set": ref_set,
                "target_set": target_set,
                "centering": centering,
                "mapping_ref_to_target": ", ".join(f"{r}->{t}" for r, t in zip(ref_conditions, perm, strict=True)),
                "is_identity": list(perm) == list(ref_conditions),
                "uses_naive": any(t not in ref_conditions for t in perm),
                "mean_spearman_rho": round(mean, 4),
                "min_spearman_rho": round(low, 4),
                "mean_spearman_rho_full": mean,
                "n_genes": n_genes,
            }
        )
    return _ranked(pd.DataFrame(rows))


def permutation_audit(
    counts: pd.DataFrame, genes: pd.Index, ref_set: str, target_set: str, conditions: Sequence[str]
) -> pd.DataFrame:
    """4! = 24: every bijection between two sets' four libraries, both centred on all four (canonical order), on the
    ``genes`` measured in all eight libraries (never zero-filled)."""
    ref_cols = [f"{ref_set}|{c}" for c in conditions]
    tgt_cols = [f"{target_set}|{c}" for c in conditions]
    rows = []
    for perm in permutations(conditions):
        pairs = [(f"{ref_set}|{r}", f"{target_set}|{t}") for r, t in zip(conditions, perm, strict=True)]
        rhos, n_genes = _panel(counts, genes, ref_cols, tgt_cols, pairs)
        mean, low = _mean_min(rhos)
        rows.append(
            {
                "reference_set": ref_set,
                "target_set": target_set,
                "centering": "all",
                "mapping_ref_to_target": ", ".join(f"{r}->{t}" for r, t in zip(conditions, perm, strict=True)),
                "is_identity": list(perm) == list(conditions),
                "mean_spearman_rho": round(mean, 4),
                "min_spearman_rho": round(low, 4),
                "mean_spearman_rho_full": mean,
                "n_genes": n_genes,
            }
        )
    return _ranked(pd.DataFrame(rows))


def _ranked(df: pd.DataFrame) -> pd.DataFrame:
    """Rank on the full-precision mean (``method="min"``: tied mappings share a rank, every one is kept and flagged
    ``tied_rank1``); undefined scores get a missing (``<NA>``) rank, never an integer."""
    df = df.sort_values(
        ["mean_spearman_rho_full", "mapping_ref_to_target"], ascending=[False, True], kind="stable", na_position="last"
    ).reset_index(drop=True)
    df.insert(0, "rank", df["mean_spearman_rho_full"].rank(ascending=False, method="min").astype("Int64"))
    df["tied_rank1"] = (df["rank"] == 1).fillna(False).astype(bool) & ((df["rank"] == 1).sum() > 1)
    return df


def rank1_mappings(df: pd.DataFrame) -> str:
    """Every rank-1 mapping, ``" | "``-joined in table order; ``undetermined`` when no score is defined."""
    top = df.loc[(df["rank"] == 1).fillna(False).astype(bool), "mapping_ref_to_target"].tolist()
    return " | ".join(top) if top else "undetermined"


def rank_text(rank: Any, n: int) -> str:
    """``"<rank> of <n>"``, or ``undetermined`` for a missing rank (never cast NaN to int)."""
    return "undetermined" if pd.isna(rank) else f"{int(rank)} of {n}"


def naive_anchor_audit(
    counts: pd.DataFrame,
    library_set: str,
    conditions: Sequence[str],
    naive: str,
    expectation: str,
) -> pd.DataFrame:
    """Rank a set's libraries by closeness to its naive library.

    Built from the set's own four libraries only: genes measured in all four (NaN = unavailable) and with counts in
    all four (fixed rule, set before any result). Primary metric: root-mean-square difference of UNCENTRED log-CPM.
    Diagnostic: Pearson correlation of the profiles centred on the four libraries. Symmetric in the two libraries
    compared, so it cannot tell a Naive <-> Saline swap from the deposited labels; it is an anchor, never an
    identification. Ties within 1e-12 share a rank; undefined metrics give a missing rank and ``undetermined``."""
    if expectation not in conditions:
        raise ValueError(f"naive expectation {expectation!r} is not one of the conditions {list(conditions)}")
    cols = [f"{library_set}|{c}" for c in conditions]
    naive_col = f"{library_set}|{naive}"
    sub = available(counts, [*cols, naive_col])
    shared = sub.index[(sub > 0).all(axis=1)]
    lc = log_cpm(sub).loc[shared]
    cen = lc.sub(lc.mean(axis=1), axis=0)
    rows = []
    for cond, col in zip(conditions, cols, strict=True):
        d = lc[col] - lc[naive_col]
        rmsd = float(np.sqrt(np.mean(d**2))) if len(shared) else np.nan
        defined = len(shared) > 2 and cen[col].std() > 0 and cen[naive_col].std() > 0
        r = float(pearsonr(cen[col], cen[naive_col])[0]) if defined else np.nan
        rows.append({"library_set": library_set, "condition": cond, "rmsd_log_cpm": rmsd, "centred_pearson": r})
    df = pd.DataFrame(rows)
    df["n_genes_available"] = len(sub)
    df["n_shared_genes"] = len(shared)
    rounded = df["rmsd_log_cpm"].round(12)
    df["rank"] = rounded.rank(method="min").astype("Int64")
    best = df.loc[(df["rank"] == 1).fillna(False).astype(bool), "condition"].tolist()
    best = best if rounded.notna().all() else []
    df["closest"] = ";".join(best) if best else "undetermined"
    df["tie"] = len(best) > 1
    df["expectation"] = expectation
    df["matches_expectation"] = best == [expectation]
    df["centred_rank"] = df["centred_pearson"].round(12).rank(ascending=False, method="min").astype("Int64")
    return df.sort_values(["rank", "condition"], na_position="last").reset_index(drop=True)


# ---------------------------------------------------------------- naive gating


def gate_cells(adata: Any, cfg: Mapping[str, Any], target: str) -> tuple[int, int, int, pd.Series]:
    """Per-cell QC of :func:`fbr_meta.core.preprocess` plus the frozen marker panels applied per cell (score of
    every panel with >= 2 genes present; a cell takes the top panel if its score is > 0, as :func:`annotate` does
    per cluster), without clustering. Returns (n_pre_qc, n_post_qc, n_gated, summed raw counts of gated cells)."""
    import scanpy as sc

    qc, markers, seed = cfg["qc"], cfg["markers"], int(cfg["seed"])
    a = adata.copy()
    a.var["mt"] = a.var_names.str.lower().str.startswith("mt-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    n_pre = a.n_obs
    a = a[(a.obs["n_genes_by_counts"] >= qc["min_genes"]) & (a.obs["pct_counts_mt"] <= qc["max_pct_mt"])].copy()
    n_post = a.n_obs
    if n_post == 0:  # nothing passes QC: zero gated cells, an all-zero (measured, not missing) profile
        return n_pre, 0, 0, pd.Series(0, index=a.var_names, dtype=np.int64)
    raw = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    scores = {}
    for ctype, panel in markers.items():
        present = [g for g in panel if g in a.var_names]
        if len(present) >= 2:
            sc.tl.score_genes(a, present, score_name="_s", random_state=seed, use_raw=False)
            scores[ctype] = a.obs["_s"].to_numpy()
    if target not in scores:
        raise ValueError(f"Marker panel {target!r} has < 2 genes in the library")
    frame = pd.DataFrame(scores, index=a.obs_names)
    label = frame.idxmax(axis=1).where(frame.max(axis=1) > 0, "Unassigned")
    gated = (label == target).to_numpy()
    summed = pd.Series(np.asarray(raw[gated].sum(axis=0)).ravel(), index=a.var_names)
    return n_pre, n_post, int(gated.sum()), summed
