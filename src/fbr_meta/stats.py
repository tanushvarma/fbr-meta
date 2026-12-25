from __future__ import annotations

import contextlib
import logging
from collections.abc import Sequence
from itertools import permutations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr

logger = logging.getLogger(__name__)


def is_sig(df: pd.DataFrame, padj_cut: float = 0.05, lfc_cut: float = 0.5) -> pd.Series:
    return (df["p_adj_BH"] < padj_cut) & (df["log2FC"].abs() >= lfc_cut)


def recurrence(
    long: pd.DataFrame,
    cell_type: str,
    items: Sequence[tuple[str, str, int]],
    padj_cut: float = 0.05,
    lfc_cut: float = 0.5,
) -> pd.DataFrame:
    cols, sig_up, sig_dn = {}, {}, {}
    for study, contrast, sign in items:
        d = long[(long["study"] == study) & (long["contrast"] == contrast) & (long["cell_type"] == cell_type)]
        if d.empty:
            continue
        d = d.set_index("gene")
        key = f"{study}:{contrast}" + (" (flipped)" if sign < 0 else "")
        signed_lfc = d["log2FC"] * sign
        cols[key] = signed_lfc
        sig = is_sig(d, padj_cut=padj_cut, lfc_cut=lfc_cut)
        sig_up[key] = sig & (signed_lfc > 0)
        sig_dn[key] = sig & (signed_lfc < 0)

    wide = pd.DataFrame(cols)
    if wide.empty:
        return pd.DataFrame()

    up = pd.DataFrame({k: v.reindex(wide.index, fill_value=False) for k, v in sig_up.items()})
    dn = pd.DataFrame({k: v.reindex(wide.index, fill_value=False) for k, v in sig_dn.items()})
    study_of = pd.Series({c: c.split(":")[0] for c in wide.columns})

    lfc_cols = list(wide.columns)
    wide.insert(0, "n_contrasts_tested", wide[lfc_cols].notna().sum(axis=1))
    wide.insert(1, "n_contrasts_up", up.sum(axis=1).astype(int))
    wide.insert(2, "n_contrasts_down", dn.sum(axis=1).astype(int))
    wide.insert(3, "n_studies_up", up.T.groupby(study_of).any().T.sum(axis=1).astype(int))
    wide.insert(4, "n_studies_down", dn.T.groupby(study_of).any().T.sum(axis=1).astype(int))
    wide.insert(5, "mean_log2FC", wide[lfc_cols].mean(axis=1).round(3))
    wide.insert(0, "cell_type", cell_type)

    wide["_s"] = wide[["n_studies_up", "n_studies_down"]].max(axis=1)
    wide["_c"] = wide[["n_contrasts_up", "n_contrasts_down"]].max(axis=1)
    wide = wide.sort_values(
        ["_s", "_c", "mean_log2FC"],
        ascending=[False, False, False],
        key=lambda s: s.abs() if s.name == "mean_log2FC" else s,
    ).drop(columns=["_s", "_c"])
    return wide.round(3).rename_axis("gene").reset_index()


def haldane_or(a: float, b: float, c: float, d: float) -> float:
    """2x2 odds ratio ``(a d) / (b c)`` with the Haldane-Anscombe +0.5 added to all four cells, always.

    Adding 0.5 unconditionally (not only when a cell is zero) keeps the observed OR, its Woolf CI and every
    null draw on one estimator, so they are comparable."""
    return float(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)))


def _or_ci95(a: int, b: int, c: int, d: int) -> tuple[float, float]:
    """Woolf 95% CI for the Haldane-Anscombe odds ratio (+0.5 on all four cells, always)."""
    aa, bb, cc, dd = float(a) + 0.5, float(b) + 0.5, float(c) + 0.5, float(d) + 0.5
    log_or = np.log((aa * dd) / (bb * cc))
    se = np.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    return round(float(np.exp(log_or - 1.96 * se)), 2), round(float(np.exp(log_or + 1.96 * se)), 2)


def detection_strata(det: np.ndarray, max_bins: int, min_genes_per_bin: int) -> np.ndarray:
    """Quantile bins of mean detection rate: ``min(max_bins, n_genes // min_genes_per_bin)`` bins (at least 1).

    Returns integer labels ``0..k-1``. When the quantile edges collapse to fewer than two unique values (e.g.
    constant detection rates), ``pd.qcut`` would label every gene NaN; all genes then share one stratum (0)."""
    det = np.asarray(det, dtype=float)
    if not np.isfinite(det).all():
        raise ValueError("detection_strata: detection rates must be finite")
    n_bins = min(int(max_bins), max(1, len(det) // int(min_genes_per_bin)))
    edges = np.unique(np.quantile(det, np.linspace(0.0, 1.0, n_bins + 1))) if len(det) else np.array([])
    if len(edges) < 2:
        return np.zeros(len(det), dtype=int)
    labels = pd.qcut(pd.Series(det), q=n_bins, labels=False, duplicates="drop").to_numpy()
    return labels.astype(int)


def _matched_or_null(
    ua: np.ndarray,
    ub: np.ndarray,
    strata: np.ndarray,
    obs_or: float,
    n_draws: int,
    seed: int,
) -> tuple[float, float, float]:
    """Expression/detection-stratified permutation null for the 2x2 overlap odds ratio.

    Within each stratum of mean detection rate, randomly selects the same number of genes as
    observed in A and independently in B, computes the resulting Haldane overlap OR across ``n_draws``,
    and returns ``(median_null_or, p95_null_or, empirical_p_ge_obs)``. ``obs_or`` must be the Haldane OR.
    """
    n_total = len(ua)
    if n_draws <= 0 or n_total == 0 or ua.sum() == 0 or ub.sum() == 0:
        return np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    stratum_info = []
    for s in np.unique(strata):
        idx = np.flatnonzero(strata == s)
        na = int(ua[idx].sum())
        nb = int(ub[idx].sum())
        if na > 0 and nb > 0:
            stratum_info.append((len(idx), na, nb))
    n_a_tot = int(ua.sum())
    n_b_tot = int(ub.sum())

    null_ors = np.empty(n_draws, dtype=float)
    for i in range(n_draws):
        k = 0
        for m, na, nb in stratum_info:
            k += int(rng.hypergeometric(na, m - na, nb))
        null_ors[i] = haldane_or(k, n_a_tot - k, n_b_tot - k, n_total - n_a_tot - n_b_tot + k)

    med = round(float(np.median(null_ors)), 2)
    p95 = round(float(np.percentile(null_ors, 95)), 2)
    emp_p = round(float((np.sum(null_ors >= obs_or) + 1) / (n_draws + 1)), 4)
    return med, p95, emp_p


PCT_EXPR_COLS = ("pct_expr_group", "pct_expr_ref")


def pair_stats(
    long: pd.DataFrame,
    cell_type: str,
    a: tuple[str, str],
    b: tuple[str, str],
    flip_a: int,
    flip_b: int,
    label: str,
    padj_cut: float,
    lfc_cut: float,
    n_null_draws: int,
    null_strata: dict[str, int],
    seed: int,
) -> dict[str, Any]:
    """Genome-wide rank agreement and signed overlap of significant genes between contrasts ``a`` and ``b``.

    ``flip_a``/``flip_b`` (+1/-1) put both contrasts on the axis scale, so ``up`` means up on the axis.

    Per direction the output keeps the raw 2x2 cells (``n_{dir}_both/A_only/B_only/neither``), the raw sample
    OR and one-sided Fisher p, and adds the Haldane OR (``or_haldane_{dir}``) with its Woolf CI. The matched null
    (``n_null_draws > 0``) is stratified by mean detection rate, binned per ``null_strata``
    (``max_bins``, ``min_genes_per_bin``); it needs ``pct_expr_group``/``pct_expr_ref`` in both inputs and raises
    ``ValueError`` without them rather than falling back to an unstratified null. ``null_n_strata`` records how
    many detection strata the null used (0 = no null drawn); ``null_stratified`` is true only when that is > 1,
    e.g. it is false when detection rates are constant and every gene falls in one stratum."""
    da = long[(long.study == a[0]) & (long.contrast == a[1]) & (long.cell_type == cell_type)].set_index("gene")
    db = long[(long.study == b[0]) & (long.contrast == b[1]) & (long.cell_type == cell_type)].set_index("gene")
    genes = da.index.intersection(db.index)
    fa = da.loc[genes, "log2FC"] * flip_a
    fb = db.loc[genes, "log2FC"] * flip_b

    rho, rho_p = spearmanr(fa, fb)
    sa = is_sig(da.loc[genes], padj_cut=padj_cut, lfc_cut=lfc_cut)
    sb = is_sig(db.loc[genes], padj_cut=padj_cut, lfc_cut=lfc_cut)
    either = sa | sb
    rho_sig = spearmanr(fa[either], fb[either])[0] if int(either.sum()) >= 3 else np.nan

    if n_null_draws > 0:
        missing = [f"{side}:{c}" for side, d in (("A", da), ("B", db)) for c in PCT_EXPR_COLS if c not in d.columns]
        if missing:
            raise ValueError(f"Stratified OR null needs detection-rate columns; missing {missing}")
        det = 0.25 * sum(d.loc[genes, c].to_numpy(dtype=float) for d in (da, db) for c in PCT_EXPR_COLS)
        strata = detection_strata(det, null_strata["max_bins"], null_strata["min_genes_per_bin"])
        n_strata = int(len(np.unique(strata)))
    else:
        strata = np.zeros(len(genes), dtype=int)
        n_strata = 0
    # Stratified only if the null was drawn within more than one detection stratum.
    null_stratified = n_strata > 1

    row: dict[str, Any] = {
        "analysis": label,
        "cell_type": cell_type,
        "n_genes_shared": len(genes),
        "spearman_all_genes": round(float(rho), 4),
        "spearman_all_nominal_p": float(rho_p),  # assumes independent genes; not for reporting
        "spearman_genes_sig_in_either": round(float(rho_sig), 4) if np.isfinite(rho_sig) else np.nan,
        "null_stratified": null_stratified,
        "null_n_strata": n_strata,
    }
    for direction, name in ((1, "up"), (-1, "down")):
        ua = sa & (fa * direction > 0)
        ub = sb & (fb * direction > 0)
        k = int((ua & ub).sum())
        a_only = int((ua & ~ub).sum())
        b_only = int((~ua & ub).sum())
        neither = int((~ua & ~ub).sum())
        odds, p = fisher_exact([[k, a_only], [b_only, neither]], alternative="greater")
        or_h = haldane_or(k, a_only, b_only, neither)
        ci_lo, ci_hi = _or_ci95(k, a_only, b_only, neither)
        null_med, null_p95, null_emp_p = _matched_or_null(
            ua.to_numpy(), ub.to_numpy(), strata, or_h, n_null_draws, seed
        )
        opp = int((ua & sb & (fb * direction < 0)).sum())
        row.update(
            {
                f"n_{name}_A": int(ua.sum()),
                f"n_{name}_B": int(ub.sum()),
                f"n_{name}_both": k,
                f"n_{name}_A_only": a_only,
                f"n_{name}_B_only": b_only,
                f"n_{name}_neither": neither,
                f"n_{name}_A_but_opposite_in_B": opp,
                # Raw sample OR a*d/(b*c) (inf when b or c is 0); kept for provenance next to the raw cells.
                f"overlap_odds_ratio_{name}": round(float(odds), 2) if np.isfinite(odds) else np.inf,
                f"or_haldane_{name}": round(or_h, 2),
                f"overlap_or_{name}_ci95_low": ci_lo,
                f"overlap_or_{name}_ci95_high": ci_hi,
                f"null_or_{name}_median": null_med,
                f"null_or_{name}_p95": null_p95,
                f"null_or_{name}_emp_p": null_emp_p,
                f"overlap_nominal_p_{name}": float(p),  # assumes independent genes; not for reporting
            }
        )
    return row


def implant_vs_saline_sets(
    de: pd.DataFrame,
    cell_type: str,
    contrasts: Sequence[str],
    padj_cut: float = 0.05,
    lfc_cut: float = 0.5,
) -> pd.DataFrame:
    """Count, per gene, the library sets in which every implant-vs-saline contrast is significant in the same direction.

    Each library set has its own saline library, so agreement across sets is not driven by one shared saline sample.
    """
    d = de[(de["cell_type"] == cell_type) & de["contrast"].isin(contrasts)].copy()
    sig = is_sig(d, padj_cut=padj_cut, lfc_cut=lfc_cut)
    d["up"] = sig & (d["log2FC"] > 0)
    d["down"] = sig & (d["log2FC"] < 0)
    per_set = d.groupby(["gene", "dataset"])[["up", "down", "contrast"]].agg(
        up=("up", "sum"), down=("down", "sum"), n_tested=("contrast", "nunique")
    )
    n = len(contrasts)
    per_set = per_set.assign(
        all_tested=per_set["n_tested"] == n, all_up=per_set["up"] == n, all_down=per_set["down"] == n
    )
    by_gene = per_set.groupby("gene")
    out = pd.DataFrame(
        {
            "n_sets_tested": by_gene["all_tested"].sum(),
            "n_sets_up": by_gene["all_up"].sum(),
            "n_sets_down": by_gene["all_down"].sum(),
        }
    ).astype(int)
    lfc = d.pivot_table(index="gene", columns=["dataset", "contrast"], values="log2FC")
    lfc.columns = [f"{ds}:{c}" for ds, c in lfc.columns]
    out = out.join(lfc.round(3))
    out.insert(0, "cell_type", cell_type)
    out["_n"] = out[["n_sets_up", "n_sets_down"]].max(axis=1)
    out["_m"] = lfc.abs().mean(axis=1).reindex(out.index)
    return out.sort_values(["_n", "_m"], ascending=False).drop(columns=["_n", "_m"]).rename_axis("gene").reset_index()


def severity_gene_support(
    severity: pd.DataFrame,
    sources: dict[str, pd.DataFrame],
    sign: int,
    padj_cut: float = 0.05,
    lfc_cut: float = 0.5,
) -> pd.DataFrame:
    """Check whether genes on the severity axis in both studies hold or reverse in other library sets.

    ``severity`` is ``recurrence()`` output for one cell type. ``sources`` maps a name to a gene-indexed frame with
    ``log2FC`` and ``p_adj_BH`` for the axis contrast (for example ECM_vs_PCL). ``sign`` is that contrast's axis sign
    (-1 when it is flipped so the more fibrotic implant is positive). Reports both raw contrast ``log2FC`` and
    severity-oriented ``log2FC_more_fibrotic_pos`` (positive = higher in more fibrotic implant), alongside symmetric
    same-direction and opposite-direction significance flags (with and without the ``lfc_cut`` filter).
    """
    up = list(severity.loc[severity["n_studies_up"] == 2, "gene"])
    down = list(severity.loc[severity["n_studies_down"] == 2, "gene"])
    out = pd.DataFrame({"severity_direction": [1] * len(up) + [-1] * len(down)}, index=pd.Index(up + down, name="gene"))
    expected = out["severity_direction"] * sign
    for name, d in sources.items():
        d = d[~d.index.duplicated(keep="first")]
        lfc = d["log2FC"].reindex(out.index)
        padj = d["p_adj_BH"].reindex(out.index)
        tested = lfc.notna()
        same = tested & (np.sign(lfc) == expected)
        opp = tested & (np.sign(lfc) == -expected)
        sig_same = same & (padj < padj_cut) & (lfc.abs() >= lfc_cut)
        sig_opp = opp & (padj < padj_cut) & (lfc.abs() >= lfc_cut)
        sig_same_nolfc = same & (padj < padj_cut)
        sig_opp_nolfc = opp & (padj < padj_cut)
        out[f"{name}_log2FC"] = lfc.round(3)
        out[f"{name}_log2FC_more_fibrotic_pos"] = (lfc * sign).round(3)
        out[f"{name}_p_adj"] = padj
        out[f"{name}_same_direction"] = same.astype(object).where(tested)
        out[f"{name}_opposite_direction"] = opp.astype(object).where(tested)
        out[f"{name}_sig_same_direction"] = sig_same.astype(object).where(tested)
        out[f"{name}_sig_opposite_direction"] = sig_opp.astype(object).where(tested)
        out[f"{name}_sig_same_fdr_only"] = sig_same_nolfc.astype(object).where(tested)
        out[f"{name}_sig_opposite_fdr_only"] = sig_opp_nolfc.astype(object).where(tested)
    return out.reset_index()


def diagnose_contrast_rotation(
    de: pd.DataFrame,
    ref_set: str = "Macrophage_sorted",
    target_sets: Sequence[str] = ("CD45_young", "CD45_old"),
    conditions: Sequence[str] = ("ECM", "PCL", "Saline"),
    cell_type: str = "Macrophage",
) -> pd.DataFrame:
    """Evaluate all 6 condition-label permutations at the contrast log2FC level.

    For each permutation mapping reference conditions (ECM, PCL, Saline) to target conditions,
    correlates reference PCL_vs_Saline, ECM_vs_Saline, and ECM_vs_PCL log2FC vectors against
    the corresponding mapped target contrasts (flipping sign when the mapped pair is reversed).
    """
    sub = de[de["cell_type"] == cell_type]

    def _get_contrast(ds: str, g1: str, g2: str) -> pd.Series:
        direct = sub[(sub["dataset"] == ds) & (sub["contrast"] == f"{g1}_vs_{g2}")]
        if not direct.empty:
            return direct.set_index("gene")["log2FC"]
        rev = sub[(sub["dataset"] == ds) & (sub["contrast"] == f"{g2}_vs_{g1}")]
        if not rev.empty:
            return -rev.set_index("gene")["log2FC"]
        return pd.Series(dtype=float)

    ref_contrasts = {
        "PCL_vs_Saline": _get_contrast(ref_set, "PCL", "Saline"),
        "ECM_vs_Saline": _get_contrast(ref_set, "ECM", "Saline"),
        "ECM_vs_PCL": _get_contrast(ref_set, "ECM", "PCL"),
    }
    rows = []
    for tset in target_sets:
        for perm in permutations(conditions):
            cmap = dict(zip(conditions, perm, strict=True))
            mapping = ", ".join(f"{r}->{cmap[r]}" for r in conditions)
            rhos: dict[str, float] = {}
            ns: dict[str, int] = {}
            for cname, ref_s in ref_contrasts.items():
                g1, g2 = cname.split("_vs_")
                tgt_s = _get_contrast(tset, cmap[g1], cmap[g2])
                shared = ref_s.index.intersection(tgt_s.index)
                ns[cname] = len(shared)
                rhos[cname] = (
                    round(float(spearmanr(ref_s.loc[shared], tgt_s.loc[shared])[0]), 4)
                    if len(shared) >= 3
                    else np.nan
                )
            rows.append(
                {
                    "reference_set": ref_set,
                    "target_set": tset,
                    "mapping_ref_to_target": mapping,
                    "is_identity": list(perm) == list(conditions),
                    "rho_PCL_vs_Saline": rhos["PCL_vs_Saline"],
                    "n_PCL_vs_Saline": ns["PCL_vs_Saline"],
                    "rho_ECM_vs_Saline": rhos["ECM_vs_Saline"],
                    "n_ECM_vs_Saline": ns["ECM_vs_Saline"],
                    "rho_ECM_vs_PCL": rhos["ECM_vs_PCL"],
                    "n_ECM_vs_PCL": ns["ECM_vs_PCL"],
                    "mean_contrast_rho": round(float(np.nanmean(list(rhos.values()))), 4),
                }
            )
    return pd.DataFrame(rows).sort_values(["target_set", "mean_contrast_rho"], ascending=[True, False])


def diagnose_label_alignment(
    counts: pd.DataFrame,
    ref_set: str = "Macrophage_sorted",
    target_sets: Sequence[str] = ("CD45_young", "CD45_old"),
    conditions: Sequence[str] = ("ECM", "PCL", "Saline"),
    top_var_genes: int = 1000,
) -> pd.DataFrame:
    """Test all 6 condition-label permutations between a reference library set
    and each target library set using within-set centered log-CPM profiles."""
    cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6
    log_cpm = np.log2(cpm + 1.0)
    top_genes = log_cpm.var(axis=1).nlargest(min(top_var_genes, len(log_cpm))).index
    mat = log_cpm.loc[top_genes]

    def _within_set_z(lib_set: str) -> pd.DataFrame:
        cols = [f"{lib_set}|{c}" for c in conditions]
        sub = mat[cols].copy()
        sub.columns = list(conditions)
        return sub.sub(sub.mean(axis=1), axis=0)

    ref_z = _within_set_z(ref_set)
    rows = []
    for tset in target_sets:
        tgt_z = _within_set_z(tset)
        for perm in permutations(conditions):
            rhos = [
                float(spearmanr(ref_z[c_ref], tgt_z[c_tgt])[0]) for c_ref, c_tgt in zip(conditions, perm, strict=True)
            ]
            mapping = ", ".join(f"{r}->{t}" for r, t in zip(conditions, perm, strict=True))
            rows.append(
                {
                    "reference_set": ref_set,
                    "target_set": tset,
                    "mapping_ref_to_target": mapping,
                    "is_identity": list(perm) == list(conditions),
                    "mean_spearman_rho": round(float(np.mean(rhos)), 4),
                    "min_spearman_rho": round(float(np.min(rhos)), 4),
                }
            )
    return pd.DataFrame(rows).sort_values(["target_set", "mean_spearman_rho"], ascending=[True, False])


def collapse_duplicate_edges(net: pd.DataFrame) -> pd.DataFrame:
    """Keep the most significant edge when orthology maps several human genes onto one mouse
    (source, target) pair, matching PROGENy's own p-value ranking (ADR-0006)."""
    out = net.sort_values("p_value", kind="stable").drop_duplicates(["source", "target"], keep="first")
    return out.sort_values(["source", "p_value"], kind="stable").reset_index(drop=True)


def run_decoupler_activity(
    adata: Any,
    hcop_path: str | Path,
    progeny_top: int,
    organism: str = "mouse",
) -> dict[str, pd.DataFrame]:
    """Compute PROGENy pathway activity (including TGFb) and CollecTRI TF
    activity (including Myc) per cell via decoupler ULM, summarized by condition.

    decoupler 1.x hard-codes a dead HCOP orthology URL, but liana skips the download when a file of
    the expected name is in the working directory, so the networks are fetched from the pinned
    file's folder (ADR-0006)."""
    import decoupler as dc

    hcop_path = Path(hcop_path).resolve()
    expected = f"human_{organism}_hcop_fifteen_column.txt.gz"
    if hcop_path.name != expected or not hcop_path.is_file():
        raise FileNotFoundError(f"decoupler needs the HCOP orthology table named {expected}; got {hcop_path}")
    with contextlib.chdir(hcop_path.parent):
        progeny = dc.get_progeny(organism=organism, top=progeny_top)
        collectri = dc.get_collectri(organism=organism, split_complexes=False)
    n_raw = len(progeny)
    progeny = collapse_duplicate_edges(progeny)
    if len(progeny) < n_raw:
        logger.info("PROGENy: collapsed %d duplicate ortholog edges (kept smallest p-value)", n_raw - len(progeny))

    out: dict[str, pd.DataFrame] = {}
    dc.run_ulm(mat=adata, net=progeny, source="source", target="target", weight="weight", use_raw=False)
    p_scores = adata.obsm["ulm_estimate"].copy()
    p_scores["condition"] = adata.obs["condition"].values
    out["progeny_mean_by_condition"] = p_scores.groupby("condition", observed=True).mean().round(4)

    dc.run_ulm(mat=adata, net=collectri, source="source", target="target", weight="weight", use_raw=False)
    tf_scores = adata.obsm["ulm_estimate"].copy()
    tf_scores["condition"] = adata.obs["condition"].values
    out["collectri_mean_by_condition"] = tf_scores.groupby("condition", observed=True).mean().round(4)
    return out


def apply_label_scenario(obj: Any, library_set: str, scenario: str, cfg: dict[str, Any]) -> Any:
    """Relabelled copy of ``obj`` (AnnData ``obs['condition']`` or a frame's ``condition`` column) under a Label
    Scenario (ADR-0010), for cells/rows of ``library_set``.

    ``as_deposited`` is the identity; ``cd45_rotated`` relabels the CD45 sets by the inverse of
    ``gse175889.audit_rotation``; ``sorted_rotated`` relabels the primary macrophage set by it (see
    :class:`fbr_meta.config.LabelScenarios`). Only config is read, never audit output. DE results are not
    relabelled: they are recomputed from relabelled cells. Raises on a condition label the rotation does not know."""
    from fbr_meta.config import label_scenarios

    cmap = label_scenarios(cfg).condition_map(library_set, scenario)
    is_frame = isinstance(obj, pd.DataFrame)
    if not is_frame and not hasattr(obj, "obs"):
        raise TypeError(f"apply_label_scenario needs an AnnData or a DataFrame, got {type(obj).__name__}")
    out = obj.copy()
    table = out if is_frame else out.obs
    if "condition" not in table.columns:
        raise KeyError("apply_label_scenario: no 'condition' column to relabel")
    col = table["condition"]
    labels = col.astype(str)
    unknown = sorted(set(labels) - set(cmap))
    if unknown:
        raise ValueError(f"{library_set}: condition labels {unknown} are not in gse175889.audit_rotation")
    new = labels.map(cmap)
    if isinstance(col.dtype, pd.CategoricalDtype):
        # Keep the original category order; append scenario labels the categories lack (else they become NaN).
        cats = list(col.cat.categories)
        cats += [c for c in pd.unique(new) if c not in cats]
        table["condition"] = pd.Categorical(new, categories=cats)
    else:
        table["condition"] = new.to_numpy()
    return out


def select_label_scenario(df: pd.DataFrame, scenario: str, include_independent: bool = True) -> pd.DataFrame:
    """Rows of one Label Scenario, plus scenario-independent rows (``label_scenario == SCENARIO_INDEPENDENT``) unless
    ``include_independent`` is false. A frame without a ``label_scenario`` column is scenario-independent and is
    returned whole."""
    from fbr_meta.config import SCENARIO_INDEPENDENT

    if "label_scenario" not in df.columns:
        return df
    keep = {scenario, SCENARIO_INDEPENDENT} if include_independent else {scenario}
    return df[df["label_scenario"].isin(keep)]


def label_scenario_summary(
    severity: pd.DataFrame,
    pair: pd.DataFrame,
    implant: pd.DataFrame,
    pseudobulk: pd.DataFrame,
    scenarios: Sequence[str],
    min_library_sets: int,
    reference: str = "as_deposited",
    cell_type: str = "Macrophage",
    pair_analysis: str | None = None,
) -> pd.DataFrame:
    """One row per Label Scenario: severity-gene counts, severity-axis overlap OR (Haldane) with Woolf CI and
    matched-null p against the external study, implant-vs-saline gene count, pseudobulk genes at padj < 0.05 per
    contrast, and ``sev_<gene>`` (``up``/``down``/``absent``) for every ``reference``-scenario severity gene.

    Inputs carry a ``label_scenario`` column: ``severity`` is ``recurrence()`` output, ``pair`` is ``pair_stats``
    rows, ``implant`` is ``implant_vs_saline_sets`` output, ``pseudobulk`` is DESeq2 results. External-study
    concordance is reported, never used to choose a scenario (ADR-0010).

    ``pair`` rows are those of ``cell_type`` and, when given, ``analysis == pair_analysis`` (the external
    severity-axis comparison); more than one remaining row per scenario raises. ``implant`` and ``pseudobulk``
    rows are restricted to ``cell_type`` when they carry a ``cell_type`` column (the pseudobulk table is
    macrophage-only by construction). A pseudobulk contrast absent from a scenario stays NaN (unavailable), never
    0."""

    def _sev(s: str) -> tuple[set[str], set[str]]:
        d = severity[(severity["label_scenario"] == s) & (severity["cell_type"] == cell_type)]
        return set(d.loc[d["n_studies_up"] == 2, "gene"]), set(d.loc[d["n_studies_down"] == 2, "gene"])

    ref_up, ref_dn = _sev(reference)
    ref_genes = sorted(ref_up) + sorted(ref_dn)
    rows = []
    for s in scenarios:
        up, dn = _sev(s)
        row: dict[str, Any] = {"label_scenario": s, "n_severity_up": len(up), "n_severity_down": len(dn)}
        p = pair[(pair["label_scenario"] == s) & (pair["cell_type"] == cell_type)]
        if pair_analysis is not None:
            p = p[p["analysis"] == pair_analysis]
        if len(p) > 1:
            raise ValueError(f"label_scenario_summary: {len(p)} pair_stats rows for {s}/{cell_type}; expected <= 1")
        for d in ("up", "down"):
            r = p.iloc[0] if not p.empty else None
            row[f"or_haldane_{d}"] = r[f"or_haldane_{d}"] if r is not None else np.nan
            row[f"or_{d}_ci95_low"] = r[f"overlap_or_{d}_ci95_low"] if r is not None else np.nan
            row[f"or_{d}_ci95_high"] = r[f"overlap_or_{d}_ci95_high"] if r is not None else np.nan
            row[f"null_or_{d}_emp_p"] = r[f"null_or_{d}_emp_p"] if r is not None else np.nan
        iv = implant[implant["label_scenario"] == s]
        if "cell_type" in iv.columns:
            iv = iv[iv["cell_type"] == cell_type]
        row["n_implant_vs_saline"] = int(
            ((iv["n_sets_up"] >= min_library_sets) | (iv["n_sets_down"] >= min_library_sets)).sum()
        )
        pb = pseudobulk[pseudobulk["label_scenario"] == s]
        if "cell_type" in pb.columns:
            pb = pb[pb["cell_type"] == cell_type]
        for contrast, d in pb.groupby("contrast", sort=False):
            row[f"pseudobulk_{contrast}_n_padj_lt_0.05"] = int((d["padj"] < 0.05).sum())
        for g in ref_genes:
            row[f"sev_{g}"] = "up" if g in up else "down" if g in dn else "absent"
        rows.append(row)
    return pd.DataFrame(rows)


def rank_label_mappings(audit: pd.DataFrame) -> pd.DataFrame:
    """:func:`diagnose_label_alignment` output with ``rank_in_target``: 1 = highest mean Spearman rho among the
    permutations of that reference/target pair (ties share the best rank)."""
    out = audit.copy()
    out["rank_in_target"] = (
        out.groupby(["reference_set", "target_set"])["mean_spearman_rho"]
        .rank(ascending=False, method="min")
        .astype(int)
    )
    return out
