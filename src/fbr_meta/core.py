from __future__ import annotations

import logging
import warnings
from collections.abc import Iterable, Mapping, Sequence
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

logger = logging.getLogger(__name__)


def benjamini_hochberg(pvalues: Sequence[float] | np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([], dtype=float)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1, dtype=float)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(adj)
    out[order] = np.clip(adj, 0.0, 1.0)
    return out


def preprocess(adata: Any, cfg: dict[str, Any]) -> Any:
    import scanpy as sc

    qc = cfg["qc"]
    seed = int(cfg["seed"])

    adata = adata.copy()
    adata.var["mt"] = adata.var_names.str.lower().str.startswith("mt-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    n0 = adata.n_obs
    keep = (adata.obs["n_genes_by_counts"] >= qc["min_genes"]) & (adata.obs["pct_counts_mt"] <= qc["max_pct_mt"])
    adata = adata[keep].copy()
    sc.pp.filter_genes(adata, min_cells=qc["min_cells_gene"])
    logger.info("QC retained %d/%d cells and %d genes", adata.n_obs, n0, adata.n_vars)

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=min(qc["n_top_hvg"], adata.n_vars),
        flavor="seurat",
    )
    n_comps = min(qc["n_pcs"], adata.n_obs - 1, int(adata.var["highly_variable"].sum()) - 1)
    n_comps = max(2, n_comps)
    sc.pp.pca(adata, n_comps=n_comps, mask_var="highly_variable", random_state=seed)
    sc.pp.neighbors(
        adata,
        n_neighbors=min(qc["n_neighbors"], max(2, adata.n_obs - 1)),
        random_state=seed,
    )
    sc.tl.leiden(
        adata,
        resolution=qc["leiden_resolution"],
        flavor="igraph",
        n_iterations=2,
        directed=False,
        random_state=seed,
    )
    sc.tl.umap(adata, random_state=seed)
    return adata


def annotate(adata: Any, markers: dict[str, list[str]], seed: int = 0) -> pd.DataFrame:
    import scanpy as sc

    cols = []
    for ctype, genes in markers.items():
        present = [g for g in genes if g in adata.var_names]
        if len(present) < 2:
            continue
        col = f"score_{ctype}"
        # use_raw=False: always score .X, so annotate_labels (which carries no .raw) scores the same matrix.
        sc.tl.score_genes(adata, present, score_name=col, random_state=seed, use_raw=False)
        cols.append(col)

    if not cols:
        raise ValueError("No marker sets had >=2 genes present in adata.var_names.")

    means = adata.obs.groupby("leiden", observed=True)[cols].mean()
    means.columns = [c.removeprefix("score_") for c in means.columns]
    label = means.idxmax(axis=1)
    label[means.max(axis=1) <= 0] = "Unassigned"
    adata.obs["cell_type"] = adata.obs["leiden"].map(label).astype(str)

    summary = means.round(3)
    summary.insert(0, "assigned", label)
    summary.insert(1, "n_cells", adata.obs["leiden"].value_counts().reindex(summary.index))
    return summary


def annotate_labels(adata: Any, markers: dict[str, list[str]], seed: int = 0) -> pd.Series:
    """Cell types :func:`annotate` would assign with ``markers``, without touching ``adata`` (same clusters,
    same scores; used to compare marker-panel variants)."""
    light = ad.AnnData(X=adata.X, obs=adata.obs[["leiden"]].copy(), var=pd.DataFrame(index=adata.var_names))
    annotate(light, markers, seed=seed)
    return light.obs["cell_type"].rename("cell_type")


def variant_markers(markers: dict[str, list[str]], overrides: dict[str, list[str]]) -> dict[str, list[str]]:
    """``markers`` with each panel named in ``overrides`` replaced; an unknown panel name raises."""
    unknown = sorted(set(overrides) - set(markers))
    if unknown:
        raise ValueError(f"Annotation variant replaces unknown marker panels {unknown}")
    return {ct: list(overrides.get(ct, genes)) for ct, genes in markers.items()}


def _tally(labels: pd.Series) -> str:
    counts = labels.value_counts()
    return ";".join(f"{k}:{int(v)}" for k, v in counts.sort_index().items())


def cell_type_reassignment(
    obs: pd.DataFrame,
    reference: pd.Series,
    variant: pd.Series,
    target: str,
    *,
    dataset: str,
) -> pd.DataFrame:
    """Per physical library, how many cells enter or leave ``target`` going from ``reference`` to ``variant``
    cell-type labels (both indexed like ``obs``). ``moved_in_from`` / ``moved_out_to`` tally the other side's
    labels, e.g. ``Neutrophil:12``."""
    rows = []
    for lib, idx in obs.groupby(LIBRARY_KEY, observed=True).groups.items():
        ref, var = reference.loc[idx].astype(str), variant.loc[idx].astype(str)
        moved_in, moved_out = (ref != target) & (var == target), (ref == target) & (var != target)
        conds = obs.loc[idx, "condition"].astype(str).unique()
        rows.append(
            {
                "dataset": dataset,
                "library": lib,
                "condition": ";".join(sorted(conds)),
                "n_cells": len(idx),
                "target_cell_type": target,
                "n_target_reference": int((ref == target).sum()),
                "n_target_variant": int((var == target).sum()),
                "n_moved_in": int(moved_in.sum()),
                "n_moved_out": int(moved_out.sum()),
                "moved_in_from": _tally(ref[moved_in]),
                "moved_out_to": _tally(var[moved_out]),
            }
        )
    return pd.DataFrame(rows)


def mural_reassignment(adata: Any, markers: dict[str, list[str]], seed: int, *, dataset: str) -> pd.DataFrame:
    """Per library, Fibroblast cells lost to the ``Mural`` panel: ``adata.obs['cell_type']`` (annotated WITH the
    panel) against an annotation without it. ``n_fibroblast_to_mural`` counts cells relabelled Fibroblast -> Mural;
    ``n_mural`` all cells labelled Mural."""
    if "Mural" not in markers:
        raise ValueError("mural_reassignment needs a 'Mural' marker panel")
    without = annotate_labels(adata, {k: v for k, v in markers.items() if k != "Mural"}, seed=seed)
    with_panel = adata.obs["cell_type"].astype(str)
    out = cell_type_reassignment(adata.obs, without, with_panel, "Fibroblast", dataset=dataset)
    lib = adata.obs[LIBRARY_KEY]
    to_mural = (without == "Fibroblast") & (with_panel == "Mural")
    out["n_fibroblast_to_mural"] = out["library"].map(to_mural.groupby(lib, observed=True).sum()).astype(int)
    out["n_mural"] = out["library"].map((with_panel == "Mural").groupby(lib, observed=True).sum()).astype(int)
    return out


def annotation_sensitivity_effects(
    adata_full: Any,
    variant_labels: pd.Series,
    target: str,
    severity_genes: Mapping[str, int],
    axis_sign: int,
    *,
    contrast: tuple[str, str],
    de_cfg: dict[str, Any],
    dataset: str,
) -> pd.DataFrame:
    """Severity-gene axis-contrast effects in ``target`` cells under the pipeline annotation (``primary``) and an
    annotation variant (``variant_labels``, indexed like ``adata_full.obs``).

    Effects come from :func:`contrast_effects` (no DE filters), so every gene keeps a signed effect;
    ``direction_kept`` compares the variant's sign with ``severity_genes[g] * axis_sign`` (NA if an arm is empty);
    ``detection_change`` is the variant's ``pct_expr_group - pct_expr_ref`` minus the primary's;
    ``sig_descriptive`` (variant, BH + ``lfc_cut``) is NA where ``run_de`` does not test the gene."""
    grp, ref = contrast
    pseudo = float(de_cfg["pseudocount_cp10k"])
    genes = sorted(severity_genes)
    prim = adata_full[adata_full.obs["cell_type"].astype(str) == target]
    var = adata_full[variant_labels.reindex(adata_full.obs_names).astype(str).to_numpy() == target].copy()
    e_p = contrast_effects(prim, grp, ref, genes, pseudo)
    e_v = contrast_effects(var, grp, ref, genes, pseudo)
    de = run_de(var, dataset, target, [contrast], de_cfg)
    padj = de.set_index("gene")["p_adj_BH"].reindex(genes) if not de.empty else pd.Series(np.nan, index=genes)
    sig = (padj < float(de_cfg["padj_cut"])) & (e_v["log2FC"].abs() >= float(de_cfg["lfc_cut"]))
    expected = pd.Series({g: int(severity_genes[g]) * int(axis_sign) for g in genes})
    kept = np.where(e_v["log2FC"].notna(), np.sign(e_v["log2FC"]) == expected, pd.NA)
    cond = var.obs["condition"].astype(str)
    return pd.DataFrame(
        {
            "dataset": dataset,
            "gene": genes,
            "expected_sign": expected.to_numpy(),
            "log2FC_primary": e_p["log2FC"].to_numpy(),
            "log2FC_variant": e_v["log2FC"].to_numpy(),
            "direction_kept": pd.array(kept, dtype="boolean"),
            "direction_kept_primary": pd.array(
                np.where(e_p["log2FC"].notna(), np.sign(e_p["log2FC"]) == expected, pd.NA), dtype="boolean"
            ),
            "detection_change": (
                (e_v["pct_expr_group"] - e_v["pct_expr_ref"]) - (e_p["pct_expr_group"] - e_p["pct_expr_ref"])
            ).to_numpy(),
            "sig_descriptive": pd.array(np.where(padj.notna(), sig, pd.NA), dtype="boolean"),
            "n_cells_group_variant": int((cond == grp).sum()),
            "n_cells_ref_variant": int((cond == ref).sum()),
        }
    )


def score_programs(adata: Any, programs: dict[str, list[str]], seed: int = 0) -> list[str]:
    import scanpy as sc

    scored = []
    for name, genes in programs.items():
        present = [g for g in genes if g in adata.var_names]
        if len(present) < 2:
            continue
        col = f"prog_{name}"
        sc.tl.score_genes(adata, present, score_name=col, random_state=seed)
        scored.append(col)
    return scored


def filter_monocyte_like(
    mac_adata: Any,
    mono_genes: Sequence[str],
    threshold: float = 0.0,
    seed: int = 0,
) -> tuple[Any, pd.DataFrame]:
    """Score per-cell monocyte-ness inside Macrophage-labeled cells and return
    a purified subset (score <= threshold) plus per-condition retention stats."""
    import scanpy as sc

    adata = mac_adata.copy()
    present = [g for g in mono_genes if g in adata.var_names]
    if len(present) < 2:
        raise ValueError(f"Need >=2 monocyte genes present; found {present}")

    sc.tl.score_genes(adata, present, score_name="monocyte_like_score", random_state=seed)
    adata.obs["is_monocyte_like"] = adata.obs["monocyte_like_score"] > threshold

    stats = (
        adata.obs.groupby("condition", observed=True)["is_monocyte_like"]
        .agg(n_total="count", n_excluded="sum")
        .reset_index()
    )
    stats["n_retained"] = stats["n_total"] - stats["n_excluded"]
    stats["pct_excluded"] = (100.0 * stats["n_excluded"] / stats["n_total"]).round(2)

    purified = adata[~adata.obs["is_monocyte_like"]].copy()
    return purified, stats


def run_de(
    adata: Any,
    dataset: str,
    cell_type: str,
    contrasts: Sequence[tuple[str, str]],
    de_cfg: dict[str, Any],
) -> pd.DataFrame:
    import scanpy as sc

    min_cells = int(de_cfg["min_cells_per_group"])
    min_pct = float(de_cfg["min_pct_expr"])
    pseudo = float(de_cfg["pseudocount_cp10k"])

    frames = []
    for grp, ref in contrasts:
        sub = adata[adata.obs["condition"].isin([grp, ref])].copy()
        g_mask = (sub.obs["condition"] == grp).to_numpy()
        r_mask = (sub.obs["condition"] == ref).to_numpy()
        if g_mask.sum() < min_cells or r_mask.sum() < min_cells:
            logger.info("Skipping %s vs %s (%d vs %d cells)", grp, ref, g_mask.sum(), r_mask.sum())
            continue

        sc.tl.rank_genes_groups(
            sub,
            "condition",
            groups=[grp],
            reference=ref,
            method="wilcoxon",
            tie_correct=True,
        )
        res = sc.get.rank_genes_groups_df(sub, group=grp).set_index("names")

        # Wilcoxon runs on log1p(CP10K); fold change uses linear CP10K means.
        x_mat = sub.X.tocsr() if sparse.issparse(sub.X) else np.asarray(sub.X)
        cp10k = x_mat.expm1() if sparse.issparse(x_mat) else np.expm1(x_mat)
        mean_g = np.asarray(cp10k[g_mask].mean(axis=0)).ravel()
        mean_r = np.asarray(cp10k[r_mask].mean(axis=0)).ravel()
        pct_g = np.asarray((x_mat[g_mask] > 0).mean(axis=0)).ravel()
        pct_r = np.asarray((x_mat[r_mask] > 0).mean(axis=0)).ravel()

        df = pd.DataFrame(
            {
                "gene": sub.var_names.astype(str),
                "log2FC": np.log2((mean_g + pseudo) / (mean_r + pseudo)),
                "mean_cp10k_group": mean_g,
                "mean_cp10k_ref": mean_r,
                "pct_expr_group": pct_g,
                "pct_expr_ref": pct_r,
                "pct_diff": pct_g - pct_r,
            }
        )
        df["p_value"] = res.loc[df["gene"], "pvals"].to_numpy()
        df = df[(df["pct_expr_group"] >= min_pct) | (df["pct_expr_ref"] >= min_pct)].copy()
        df["p_adj_BH"] = benjamini_hochberg(df["p_value"].to_numpy())
        df["rank_abs_log2FC"] = df["log2FC"].abs().rank(ascending=False, method="min").astype(int)

        df.insert(0, "dataset", dataset)
        df.insert(1, "cell_type", cell_type)
        df.insert(2, "contrast", f"{grp}_vs_{ref}")
        df["n_cells_group"] = int(g_mask.sum())
        df["n_cells_ref"] = int(r_mask.sum())
        df["direction"] = np.where(df["log2FC"] > 0, f"up_in_{grp}", f"up_in_{ref}")
        frames.append(df)

    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


LIBRARY_KEY = "sample"  # obs column naming the physical library (GSM / 10x sample) in every loader


def doublet_call_column(multiplier: float) -> str:
    """``obs`` column holding the top-k doublet calls at one expected-rate ``multiplier`` (e.g. ``doublet_call_x1``)."""
    return f"doublet_call_x{float(multiplier):g}"


def scrublet_separation(obs_scores: np.ndarray, sim_scores: np.ndarray, observed_quantile: float) -> float:
    """Excess of simulated doublets above the observed score quantile ``q``: ``P(sim > Q_q(obs)) - (1 - q)``.

    If the simulated doublets scored like the observed cells, a fraction ``1 - q`` of them would exceed the
    observed ``q``-quantile, so the excess is ~0 (or negative: summed homotypic doublets are less noisy than
    singlets). Heterotypic simulated doublets (e.g. macrophage + neutrophil) land in their own neighbourhoods and
    score above almost every observed cell, which pushes the excess up towards the heterotypic fraction.
    Simulated doublets also carry twice the depth, so even homogeneous libraries reach ~0.05-0.14 at realistic
    size; the configured margin must sit above that.

    Non-finite scores (cells Scrublet filtered out, which it leaves as NaN) are ignored; with no finite observed
    or simulated score the excess is NaN, which callers treat as no separation.
    """
    obs_scores = np.asarray(obs_scores, dtype=float)
    sim_scores = np.asarray(sim_scores, dtype=float)
    obs_scores, sim_scores = obs_scores[np.isfinite(obs_scores)], sim_scores[np.isfinite(sim_scores)]
    if obs_scores.size == 0 or sim_scores.size == 0:
        return float("nan")
    threshold = float(np.quantile(obs_scores, observed_quantile))
    return float(np.mean(sim_scores > threshold) - (1.0 - observed_quantile))


def _scrublet_pc_cap(counts_adata: Any) -> int:
    """Largest PCA rank Scrublet can fit on this library: ``min(cells, genes) - 1`` after the gene selection
    ``sc.pp.scrublet`` applies internally (genes in >= 3 cells, cells with >= 3 genes, highly variable genes on
    log1p CP10K), which is mirrored here because that selection can leave far fewer genes than the input."""
    import scanpy as sc

    a = counts_adata.copy()
    sc.pp.filter_genes(a, min_cells=3)
    sc.pp.filter_cells(a, min_genes=3)
    if a.n_obs < 3 or a.n_vars < 3:
        return 0
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sc.pp.highly_variable_genes(a)
    return int(min(a.n_obs, int(a.var["highly_variable"].sum())) - 1)


def detect_doublets(
    adata_full_library: Any, cfg_scrublet: dict[str, Any], seed: int, *, dataset: str
) -> tuple[Any, pd.DataFrame]:
    """Scrublet per physical library on ALL annotated cells, with expected-rate top-k calls.

    Run this before cell-type subsetting: heterotypic doublets (e.g. macrophage + neutrophil) are only
    recognisable against the cell types they are made of. Raw counts must be in ``layers['counts']``; libraries
    are the values of ``obs['sample']``.

    Per library with ``n`` cells: expected doublet rate ``r = rate_per_1000_cells * n / 1000`` (10x loading
    guidance); for each ``m`` in ``rate_multipliers`` the ``round(r * m * n)`` highest-scoring cells are called
    (``obs[doublet_call_x{m}]``). Calls are a sensitivity device, not true doublet labels.

    Status per library:

    - ``too_few_cells``: ``n < min_cells``; Scrublet is not run, scores are NaN, nothing is called.
    - ``indeterminate``: the scores do not separate simulated doublets from observed cells, so top-k calls would
      pick cells at random. Rule (``indeterminate_rule``): with ``q = observed_quantile``, the fraction of
      simulated doublets scoring above the observed ``q``-quantile exceeds the ``1 - q`` expected under no
      separation by less than ``min_sim_excess`` (see :func:`scrublet_separation`). Scores are kept, nothing is
      called. Also used, with NaN scores, when Scrublet's gene selection leaves too few genes for a 2-component
      PCA (``n_prin_comps`` is otherwise capped at what the library supports).
    - ``called``: otherwise.

    Returns ``(adata, summary_df)``: a copy with ``obs['doublet_score']`` and one boolean call column per
    multiplier, and one summary row per library and multiplier with ``dataset, library, condition, n_cells,
    expected_rate, multiplier, n_called, status, headline, separation_excess, n_unscored`` (``headline`` marks
    the ``headline_multiplier`` rows; ``n_unscored`` counts cells Scrublet filtered out, which get NaN scores and
    are never called).
    """
    import scanpy as sc

    min_cells = int(cfg_scrublet["min_cells"])
    rate_per_1000 = float(cfg_scrublet["rate_per_1000_cells"])
    multipliers = [float(m) for m in cfg_scrublet["rate_multipliers"]]
    headline = float(cfg_scrublet["headline_multiplier"])
    if headline not in multipliers:
        raise ValueError(f"scrublet.headline_multiplier {headline} is not one of rate_multipliers {multipliers}")
    rule = cfg_scrublet["indeterminate_rule"]
    obs_q, min_excess = float(rule["observed_quantile"]), float(rule["min_sim_excess"])
    n_pcs_cfg = int(cfg_scrublet["n_prin_comps"])

    out = adata_full_library.copy()
    scores = pd.Series(np.nan, index=out.obs_names, dtype=float)
    calls = {m: pd.Series(False, index=out.obs_names, dtype=bool) for m in multipliers}
    rows = []
    for library, obs in out.obs.groupby(LIBRARY_KEY, observed=True, sort=True):
        conditions = obs["condition"].astype(str).unique()
        if len(conditions) != 1:
            raise ValueError(f"{dataset} library {library}: expected one condition, got {list(conditions)}")
        n_cells = len(obs)
        expected_rate = rate_per_1000 * n_cells / 1000.0
        excess, n_unscored = np.nan, 0
        sub = None
        if n_cells < min_cells:
            status = "too_few_cells"
        else:
            sub = out[obs.index].copy()
            sub.X = sub.layers["counts"].copy()
            n_pcs = min(n_pcs_cfg, _scrublet_pc_cap(sub))
            if n_pcs < 2:
                logger.warning("%s library %s: too few informative genes/cells for Scrublet", dataset, library)
                status, n_unscored, sub = "indeterminate", n_cells, None
        if sub is not None:
            # ``threshold`` only sets Scrublet's own ``predicted_doublet``, which is ignored here (calls are top-k);
            # passing it avoids Scrublet's automatic histogram threshold.
            with warnings.catch_warnings():
                # Scrublet divides by its detectable-doublet fraction, which is 0 under the unused threshold.
                warnings.filterwarnings("ignore", "invalid value encountered", RuntimeWarning)
                sc.pp.scrublet(
                    sub,
                    n_prin_comps=n_pcs,
                    expected_doublet_rate=expected_rate,
                    threshold=1.0,
                    random_state=seed,
                    verbose=False,
                )
            lib_scores = sub.obs["doublet_score"].to_numpy(dtype=float)
            scores.loc[obs.index] = lib_scores
            scored = np.isfinite(lib_scores)
            n_unscored = int((~scored).sum())
            excess = scrublet_separation(lib_scores, np.asarray(sub.uns["scrublet"]["doublet_scores_sim"]), obs_q)
            status = "called" if np.isfinite(excess) and excess >= min_excess else "indeterminate"
            if status == "called":
                idx = np.flatnonzero(scored)
                order = obs.index[idx[np.argsort(-lib_scores[idx], kind="stable")]]
                for m in multipliers:
                    k = int(round(expected_rate * m * n_cells))
                    calls[m].loc[order[:k]] = True
        for m in multipliers:
            rows.append(
                {
                    "dataset": dataset,
                    "library": str(library),
                    "condition": str(conditions[0]),
                    "n_cells": n_cells,
                    "expected_rate": expected_rate,
                    "multiplier": m,
                    "n_called": int(calls[m].loc[obs.index].sum()),
                    "status": status,
                    "headline": m == headline,
                    "separation_excess": excess,
                    "n_unscored": n_unscored,
                }
            )
    out.obs["doublet_score"] = scores.to_numpy()
    for m in multipliers:
        out.obs[doublet_call_column(m)] = calls[m].to_numpy()
    return out, pd.DataFrame(rows)


def _csr_counts(adata: Any) -> sparse.csr_matrix:
    raw = adata.layers["counts"]
    return sparse.csr_matrix(raw, dtype=np.float64) if not sparse.issparse(raw) else raw.tocsr().astype(np.float64)


def _subtract_profile(
    counts: sparse.csr_matrix, cell_fraction: np.ndarray, cell_profile_row: np.ndarray, profiles: np.ndarray
) -> sparse.csr_matrix:
    """``max(0, x_ig - f_i * u_i * p_{lib(i), g})`` on the stored entries of ``counts`` (zeros stay zero).

    ``cell_fraction[i]`` = f_i (0 leaves the cell untouched), ``cell_profile_row[i]`` indexes ``profiles``
    (rows = normalised source profiles); ``u_i`` is the cell's original UMI total.
    """
    umi = np.asarray(counts.sum(axis=1)).ravel()
    row_of = np.repeat(np.arange(counts.shape[0]), np.diff(counts.indptr))
    sub = cell_fraction[row_of] * umi[row_of] * profiles[cell_profile_row[row_of], counts.indices]
    out = counts.copy()
    out.data = np.maximum(0.0, counts.data - sub)
    return out


def _cp10k(counts: sparse.csr_matrix) -> sparse.csr_matrix:
    totals = np.asarray(counts.sum(axis=1)).ravel()
    scale = np.divide(1e4, totals, out=np.zeros_like(totals), where=totals > 0)
    return sparse.csr_matrix(sparse.diags(scale) @ counts)


def _contrast_effects(
    cp10k: sparse.csr_matrix, g_mask: np.ndarray, r_mask: np.ndarray, cols: np.ndarray, pseudo: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``run_de``'s fold change (log2 of linear CP10K means + pseudocount) and detection for columns ``cols``."""
    x = cp10k[:, cols]
    mean_g = np.asarray(x[g_mask].mean(axis=0)).ravel()
    mean_r = np.asarray(x[r_mask].mean(axis=0)).ravel()
    pct_g = np.asarray((x[g_mask] > 0).mean(axis=0)).ravel()
    pct_r = np.asarray((x[r_mask] > 0).mean(axis=0)).ravel()
    return np.log2((mean_g + pseudo) / (mean_r + pseudo)), pct_g, pct_r


def contrast_effects(adata: Any, grp: str, ref: str, genes: Sequence[str], pseudo: float) -> pd.DataFrame:
    """Measured ``log2FC``, ``pct_expr_group``, ``pct_expr_ref`` for ``genes`` on log1p-CP10K ``adata.X``, with
    ``run_de``'s conventions but none of its filters (min cells, min_pct): a gene below the DE detection cutoff
    keeps its signed effect. All NaN when either arm has no cells; genes absent from ``adata`` are NaN."""
    cols = ["log2FC", "pct_expr_group", "pct_expr_ref"]
    out = pd.DataFrame(np.nan, index=pd.Index(list(genes), name="gene"), columns=cols)
    cond = adata.obs["condition"].astype(str).to_numpy()
    g_mask, r_mask = cond == grp, cond == ref
    present = [g for g in genes if g in adata.var_names]
    if not (g_mask.any() and r_mask.any()) or not present:
        return out
    x = adata[:, present].X
    cp = sparse.csr_matrix(x).expm1() if sparse.issparse(x) else sparse.csr_matrix(np.expm1(np.asarray(x)))
    lfc, pct_g, pct_r = _contrast_effects(cp, g_mask, r_mask, np.arange(len(present)), pseudo)
    out.loc[present, cols] = np.column_stack([lfc, pct_g, pct_r])
    return out


def severity_directions(up: Iterable[str], down: Iterable[str]) -> dict[str, int]:
    """Severity gene -> axis direction (+1 up, -1 down), in a hash-seed-independent order: sorted up genes, then
    sorted down genes. A gene in both sets maps to -1 (down is applied last). Keys are iterated by every
    severity-gene output (e.g. ``contaminant_source_per_gene.csv``), so set iteration order must not leak in."""
    return {**{g: 1 for g in sorted(up)}, **{g: -1 for g in sorted(down)}}


def check_anchor_disjoint(anchor_markers: Sequence[str], severity_genes: Sequence[str]) -> None:
    """Anchor Markers must not be severity genes, or the fraction estimate would absorb the effect it bounds."""
    shared = sorted(set(anchor_markers) & set(severity_genes))
    if shared:
        raise ValueError(f"contaminant_source.anchor_markers overlap the severity genes: {shared}")


def resolve_anchors(
    anchor_markers: Sequence[str], severity_genes: Sequence[str], min_anchors: int
) -> tuple[list[str], list[str]]:
    """Split the configured Anchor Markers into ``(kept, dropped)``: anchors that are severity genes under the
    current Label Scenario are dropped (the fraction estimate must not absorb the effect it bounds). A rotated
    scenario recomputes the severity genes, so the overlap is scenario-specific. Raises when fewer than
    ``min_anchors`` remain."""
    sev = set(severity_genes)
    kept = [a for a in anchor_markers if a not in sev]
    dropped = [a for a in anchor_markers if a in sev]
    if len(kept) < int(min_anchors):
        raise ValueError(
            f"contaminant_source: only {len(kept)} anchor markers remain after dropping severity genes {dropped}; "
            f"need >= {int(min_anchors)} (min_anchors)"
        )
    return kept, dropped


def contaminant_source_bound(
    adata_full_library: Any,
    target_cell_type: str,
    cfg_cs: dict[str, Any],
    severity_genes: Mapping[str, int],
    axis_sign: int,
    *,
    contrast: tuple[str, str],
    de_cfg: dict[str, Any],
    dataset: str,
    seed: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Contaminant-Source Sensitivity Bound for the severity genes (ADR-0011). A bound, not ambient correction.

    ``adata_full_library`` is the annotated full dataset (all cell types, raw counts in ``layers['counts']``,
    libraries in ``obs['sample']``). ``severity_genes`` maps gene -> axis direction (+1 = up in the more-fibrotic
    implant); ``axis_sign`` is the dataset's ``cross_study_axes`` sign for ``contrast = (group, ref)``, so a
    gene's expected sign on this dataset's ``log2FC`` scale is ``direction * axis_sign`` and the more-fibrotic
    library is ``group`` if ``axis_sign > 0`` else ``ref``.

    Source profile per library (``source_status``): the summed raw counts of the library's own
    ``source_cell_type`` cells if it has at least ``min_source_cells`` (``own_library``); otherwise the pooled
    source cells of all libraries in the dataset (``borrowed``), if they reach ``min_source_cells``; otherwise
    ``unavailable``. Profiles are normalised to sum 1.

    Fraction estimate per library: ``(anchor UMIs / all UMIs in its target cells) / (anchor UMIs / all UMIs in
    its source profile)``, clipped to [0, 1]. This assumes (i) target cells express no Anchor Marker themselves,
    so every target anchor UMI is contamination, and (ii) contaminating RNA has the composition of the source
    profile. Real anchor expression in target cells or a source profile poorer in anchors than the true
    contaminant both inflate the estimate, so it errs towards plausible upper values.

    Bound: for each fraction ``f`` in ``tipping_grid`` and each mode in ``modes`` (``symmetric``: every library
    in the contrast; ``more_fibrotic_only``: only the more-fibrotic library), every affected target cell ``i``
    loses ``f * u_i * p_g`` counts of each gene (floored at 0; ``u_i`` = its UMI total), then the per-gene signed
    ``log2FC`` and detection are recomputed with ``run_de``'s conventions on the renormalised CP10K. A mode is
    skipped (logged) if a library it touches has no profile.

    Variants (``variant`` column): ``primary`` (all anchors, all source cells); ``loo_anchor:<gene>`` (fraction
    estimate without one anchor; fraction rows only, since the profile is unchanged); ``half_cells:<k>``
    (``leave_cells_out.n_resamples`` resamples keeping ``keep_fraction`` of each source cell set, without
    replacement; fraction and per-gene rows). Wilcoxon significance (``sig_descriptive``: BH ``p_adj`` below
    ``padj_cut`` and ``|log2FC| >= lfc_cut``, descriptive only) is computed for ``primary`` only, NA otherwise.

    Returns ``(per_gene_df, fraction_df)``; the tipping table is :func:`tipping_fractions` of ``per_gene_df``.
    """
    anchors_cfg = list(cfg_cs["anchor_markers"])
    check_anchor_disjoint(anchors_cfg, list(severity_genes))
    source_type = str(cfg_cs["source_cell_type"])
    min_source = int(cfg_cs["min_source_cells"])
    grid = [float(f) for f in cfg_cs["tipping_grid"]]
    modes = list(cfg_cs["modes"])
    unknown = set(modes) - {"symmetric", "more_fibrotic_only"}
    if unknown:
        raise ValueError(f"contaminant_source.modes: unknown {sorted(unknown)}")
    loco = cfg_cs["leave_cells_out"]
    grp, ref = contrast
    more_fibrotic = grp if axis_sign > 0 else ref
    pseudo = float(de_cfg["pseudocount_cp10k"])
    padj_cut, lfc_cut = float(de_cfg["padj_cut"]), float(de_cfg["lfc_cut"])

    var_names = pd.Index(adata_full_library.var_names.astype(str))
    anchors = [g for g in anchors_cfg if g in var_names]
    genes = [g for g in severity_genes if g in var_names]
    missing = sorted(set(severity_genes) - set(genes))
    if missing:
        logger.info("%s: severity genes absent from the matrix, skipped: %s", dataset, missing)
    gene_cols = var_names.get_indexer(genes)
    anchor_cols = var_names.get_indexer(anchors)
    expected = np.array([np.sign(severity_genes[g]) * np.sign(axis_sign) for g in genes])

    obs = adata_full_library.obs
    counts = _csr_counts(adata_full_library)
    cell_type = obs["cell_type"].astype(str).to_numpy()
    library = obs[LIBRARY_KEY].astype(str).to_numpy()
    condition = obs["condition"].astype(str).to_numpy()
    libraries = sorted(pd.unique(library))
    lib_condition = {lib: condition[library == lib][0] for lib in libraries}
    source_idx = {lib: np.flatnonzero((cell_type == source_type) & (library == lib)) for lib in libraries}
    pooled_idx = np.flatnonzero(cell_type == source_type)

    status = {}
    for lib in libraries:
        if len(source_idx[lib]) >= min_source:
            status[lib] = "own_library"
        elif len(pooled_idx) >= min_source:
            status[lib] = "borrowed"
        else:
            status[lib] = "unavailable"

    def source_sets(rng: np.random.Generator | None) -> dict[str, np.ndarray]:
        """Source cell indices per library (own or pooled), optionally subsampled without replacement."""

        def pick(idx: np.ndarray) -> np.ndarray:
            if rng is None:
                return idx
            k = max(1, int(round(float(loco["keep_fraction"]) * len(idx))))
            return np.sort(rng.choice(idx, size=k, replace=False))

        own = {lib: pick(source_idx[lib]) for lib in libraries if status[lib] == "own_library"}
        pooled = pick(pooled_idx) if any(s == "borrowed" for s in status.values()) else None
        return {lib: own[lib] if lib in own else pooled for lib in libraries if status[lib] != "unavailable"}

    tgt = cell_type == target_cell_type
    tgt_counts = counts[tgt]
    tgt_library = library[tgt]
    tgt_condition = condition[tgt]
    tgt_umi = np.asarray(tgt_counts.sum(axis=1)).ravel()
    # Per library: total target UMIs and target UMIs of each anchor (columns follow ``anchors``).
    lib_umi = {lib: float(tgt_umi[tgt_library == lib].sum()) for lib in libraries}
    lib_anchor_umi = {
        lib: np.asarray(tgt_counts[tgt_library == lib][:, anchor_cols].sum(axis=0)).ravel() for lib in libraries
    }

    def fraction_rows(variant: str, sets: dict[str, np.ndarray], anchor_mask: np.ndarray) -> list[dict]:
        rows = []
        for lib in libraries:
            frac_tgt = lib_anchor_umi[lib][anchor_mask].sum() / lib_umi[lib] if lib_umi[lib] > 0 else np.nan
            frac_src = est = np.nan
            if lib in sets:
                prof = np.asarray(counts[sets[lib]].sum(axis=0)).ravel()
                frac_src = prof[anchor_cols[anchor_mask]].sum() / prof.sum()
                if frac_src > 0:
                    est = float(np.clip(frac_tgt / frac_src, 0.0, 1.0))
            rows.append(
                {
                    "dataset": dataset,
                    "library": lib,
                    "condition": lib_condition[lib],
                    "variant": variant,
                    "source_status": status[lib],
                    "source_libraries": ";".join(sorted(set(library[sets[lib]]))) if lib in sets else "",
                    "n_source_cells": len(sets[lib]) if lib in sets else 0,
                    "n_target_cells": int((tgt_library == lib).sum()),
                    "anchors_used": ";".join(np.asarray(anchors, dtype=str)[anchor_mask]),
                    "anchor_frac_target": frac_tgt,
                    "anchor_frac_source": frac_src,
                    "estimated_fraction": est,
                    "contrast_status": "ok" if contrast_ok else "empty_contrast_arm",
                }
            )
        return rows

    in_contrast = np.isin(tgt_condition, [grp, ref])
    g_mask = tgt_condition[in_contrast] == grp
    r_mask = tgt_condition[in_contrast] == ref
    c_counts = tgt_counts[in_contrast]
    c_library = tgt_library[in_contrast]
    c_obs = obs.loc[tgt][["condition"]].iloc[np.flatnonzero(in_contrast)].copy()
    contrast_libs = sorted(pd.unique(c_library))
    contrast_ok = bool(g_mask.any() and r_mask.any())
    if contrast_ok:
        _, base_pct_g, base_pct_r = _contrast_effects(_cp10k(c_counts), g_mask, r_mask, gene_cols, pseudo)
        base_pct_diff = base_pct_g - base_pct_r
    else:
        logger.warning(
            "%s: no %s cells in %s (%d) or %s (%d); contaminant bound skipped",
            dataset, target_cell_type, grp, int(g_mask.sum()), ref, int(r_mask.sum()),
        )

    def gene_rows(variant: str, sets: dict[str, np.ndarray], with_sig: bool) -> list[pd.DataFrame]:
        lib_row = {lib: k for k, lib in enumerate(contrast_libs)}
        profiles = np.zeros((len(contrast_libs), counts.shape[1]))
        for lib in contrast_libs:
            if lib in sets:
                prof = np.asarray(counts[sets[lib]].sum(axis=0)).ravel()
                profiles[lib_row[lib]] = prof / prof.sum()
        cell_row = np.array([lib_row[lib] for lib in c_library], dtype=int)
        frames = []
        for mode in modes:
            touched = contrast_libs if mode == "symmetric" else [
                lib for lib in contrast_libs if lib_condition[lib] == more_fibrotic
            ]
            lacking = [lib for lib in touched if lib not in sets]
            if lacking:
                logger.warning("%s %s %s: no source profile for %s; mode skipped", dataset, variant, mode, lacking)
                continue
            hit = np.isin(c_library, touched)
            for f in grid:
                new = _subtract_profile(c_counts, np.where(hit, f, 0.0), cell_row, profiles)
                cp = _cp10k(new)
                lfc, pct_g, pct_r = _contrast_effects(cp, g_mask, r_mask, gene_cols, pseudo)
                sig = pd.Series(pd.NA, index=genes, dtype="boolean")
                if with_sig:
                    log_cp = cp.copy()
                    log_cp.data = np.log1p(log_cp.data)
                    de = run_de(
                        ad.AnnData(log_cp, obs=c_obs, var=pd.DataFrame(index=var_names)),
                        dataset,
                        target_cell_type,
                        [(grp, ref)],
                        de_cfg,
                    )
                    if not de.empty:
                        de = de.set_index("gene").reindex(genes)
                        tested = de["p_adj_BH"].notna().to_numpy()
                        s = (de["p_adj_BH"] < padj_cut) & (de["log2FC"].abs() >= lfc_cut)
                        sig = pd.Series(pd.array(np.where(tested, s, pd.NA), dtype="boolean"), index=genes)
                frames.append(
                    pd.DataFrame(
                        {
                            "dataset": dataset,
                            "gene": genes,
                            "mode": mode,
                            "fraction": f,
                            "variant": variant,
                            "expected_sign": expected.astype(int),
                            "log2FC": lfc,
                            "direction_kept": np.sign(lfc) == expected,
                            "pct_expr_group": pct_g,
                            "pct_expr_ref": pct_r,
                            "detection_change": (pct_g - pct_r) - base_pct_diff,
                            "sig_descriptive": sig.to_numpy(),
                        }
                    )
                )
        return frames

    all_anchors = np.ones(len(anchors), dtype=bool)
    primary_sets = source_sets(None)
    frac_rows = fraction_rows("primary", primary_sets, all_anchors)
    for k, a in enumerate(anchors):
        mask = all_anchors.copy()
        mask[k] = False
        frac_rows += fraction_rows(f"loo_anchor:{a}", primary_sets, mask)
    per_gene = gene_rows("primary", primary_sets, with_sig=True) if contrast_ok else []
    rng = np.random.default_rng(seed)
    for k in range(int(loco["n_resamples"])):
        sets = source_sets(rng)
        frac_rows += fraction_rows(f"half_cells:{k}", sets, all_anchors)
        if contrast_ok:
            per_gene += gene_rows(f"half_cells:{k}", sets, with_sig=False)

    per_gene_df = pd.concat(per_gene, ignore_index=True) if per_gene else pd.DataFrame(
        columns=["dataset", "gene", "mode", "fraction", "variant", "expected_sign", "log2FC", "direction_kept",
                 "pct_expr_group", "pct_expr_ref", "detection_change", "sig_descriptive"]
    )
    per_gene_df["sig_descriptive"] = per_gene_df["sig_descriptive"].astype("boolean")
    return per_gene_df, pd.DataFrame(frac_rows)


def tipping_fractions(per_gene_df: pd.DataFrame) -> pd.DataFrame:
    """Tipping Fraction per ``(dataset, variant, gene, mode)``: smallest grid fraction at which the gene loses its
    expected direction (``direction_kept`` False); NaN if it keeps it across the whole grid. A value of 0 means
    the gene lacks its expected direction even without subtraction (e.g. a zero fold change)."""
    keys = ["dataset", "variant", "gene", "mode"]
    if per_gene_df.empty:
        return pd.DataFrame(columns=[*keys, "tipping_fraction"])
    lost = per_gene_df[~per_gene_df["direction_kept"].astype(bool)]
    tip = lost.groupby(keys, sort=False)["fraction"].min()
    out = per_gene_df[keys].drop_duplicates().set_index(keys)
    out["tipping_fraction"] = tip.reindex(out.index)
    return out.reset_index()


def equal_cell_target(adata: Any, grp: str, ref: str) -> int:
    """Cells per condition available for an equal-cell comparison of ``grp`` vs ``ref``: ``min(n_grp, n_ref)``."""
    cond = adata.obs["condition"]
    return int(min((cond == grp).sum(), (cond == ref).sum()))


def downsample_de_stability(
    adata: Any,
    dataset: str,
    cell_type: str,
    grp: str,
    ref: str,
    de_cfg: dict[str, Any],
    n_repeats: int,
    seed: int,
    n_cells_override: int | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Repeat DE after downsampling both conditions to equal cell counts ``min(n_grp, n_ref)``.

    ``n_cells_override`` sets a shared target (e.g. the smaller of two time points' targets) so that results
    from different AnnData objects are compared at the same depth; it may not exceed this object's own target.

    Returns ``(per_repeat, per_gene)``. ``per_repeat`` has one row per repeat with DE counts. ``per_gene`` has one
    row per gene tested in the full data or any repeat, with ``full_log2FC`` (DE on all cells), ``freq_sig_up`` /
    ``freq_sig_down`` (fraction of repeats significant with log2FC > 0 / < 0), ``median_log2FC`` (over repeats
    in which the gene was tested), ``n_repeats_tested`` and ``frac_same_sign`` (fraction of all repeats whose
    log2FC sign matches the full-data sign; untested repeats count as not matching). A repeat whose DE is empty
    (too few cells) contributes zero significant genes.
    """
    rng = np.random.default_rng(seed)
    idx_g = np.flatnonzero((adata.obs["condition"] == grp).to_numpy())
    idx_r = np.flatnonzero((adata.obs["condition"] == ref).to_numpy())
    n_base = min(len(idx_g), len(idx_r))
    if n_cells_override is not None and n_cells_override > n_base:
        raise ValueError(f"{dataset} {grp} vs {ref}: n_cells_override={n_cells_override} exceeds {n_base} available")
    n_target = n_base if n_cells_override is None else int(n_cells_override)
    padj_cut = float(de_cfg["padj_cut"])
    lfc_cut = float(de_cfg["lfc_cut"])
    contrast = f"{grp}_vs_{ref}"

    full = run_de(adata, dataset, cell_type, [(grp, ref)], de_cfg)
    full_lfc = full.set_index("gene")["log2FC"] if not full.empty else pd.Series(dtype=float)

    rep_rows, rep_lfc, rep_sig = [], {}, {}
    for rep in range(n_repeats):
        sel_g = rng.choice(idx_g, size=n_target, replace=False)
        sel_r = rng.choice(idx_r, size=n_target, replace=False)
        sub = adata[np.concatenate([sel_g, sel_r])].copy()
        d = run_de(sub, dataset, cell_type, [(grp, ref)], de_cfg)
        if d.empty:
            logger.info("%s %s repeat %d: empty DE, counted as 0 significant genes", dataset, contrast, rep)
            lfc = pd.Series(dtype=float)
            sig = pd.Series(dtype=bool)
        else:
            d = d.set_index("gene")
            lfc = d["log2FC"]
            sig = (d["p_adj_BH"] < padj_cut) & (lfc.abs() >= lfc_cut)
        rep_lfc[rep], rep_sig[rep] = lfc, sig
        rep_rows.append(
            {
                "dataset": dataset,
                "cell_type": cell_type,
                "contrast": contrast,
                "repeat": rep,
                "n_per_group": int(n_target),
                "n_DE": int(sig.sum()),
                "n_up": int((sig & (lfc > 0)).sum()),
                "n_down": int((sig & (lfc < 0)).sum()),
            }
        )

    genes = full_lfc.index.union(pd.Index([g for s in rep_lfc.values() for g in s.index])).unique()
    lfc_mat = pd.DataFrame({r: s.reindex(genes) for r, s in rep_lfc.items()}, index=genes)
    sig_mat = pd.DataFrame(
        {r: s.reindex(genes, fill_value=False).astype(bool) for r, s in rep_sig.items()}, index=genes
    )
    full_sign = np.sign(full_lfc.reindex(genes))
    denom = float(n_repeats) if n_repeats else np.nan
    same_sign = np.sign(lfc_mat).eq(full_sign, axis=0) & full_sign.ne(0).to_numpy()[:, None]
    per_gene = pd.DataFrame(
        {
            "dataset": dataset,
            "cell_type": cell_type,
            "contrast": contrast,
            "n_per_group": int(n_target),
            "full_log2FC": full_lfc.reindex(genes),
            "freq_sig_up": (sig_mat & (lfc_mat > 0)).sum(axis=1) / denom,
            "freq_sig_down": (sig_mat & (lfc_mat < 0)).sum(axis=1) / denom,
            "median_log2FC": lfc_mat.median(axis=1, skipna=True),
            "n_repeats_tested": lfc_mat.notna().sum(axis=1).astype(int),
            "frac_same_sign": same_sign.sum(axis=1) / denom,
        },
        index=genes,
    )
    per_gene.loc[full_sign.isna() | full_sign.eq(0), "frac_same_sign"] = np.nan
    return pd.DataFrame(rep_rows), per_gene.rename_axis("gene").reset_index()


def directional_retention(per_gene: pd.DataFrame, expected_sign: pd.Series) -> pd.Series:
    """Per-gene fraction of downsampling repeats significant in the EXPECTED direction.

    ``expected_sign`` maps gene -> +1/-1 on this dataset's own log2FC scale; genes absent from ``per_gene``
    (never tested) get 0."""
    pg = per_gene.set_index("gene").reindex(expected_sign.index)
    freq = np.where(expected_sign > 0, pg["freq_sig_up"], pg["freq_sig_down"])
    return pd.Series(freq, index=expected_sign.index, dtype=float).fillna(0.0)


def add_concordance(de: pd.DataFrame, padj_cut: float = 0.05) -> pd.DataFrame:
    sig = de[de["p_adj_BH"] < padj_cut].copy()
    sig["sign"] = np.sign(sig["log2FC"])
    counts = (
        sig.groupby(["cell_type", "contrast", "gene", "sign"])["dataset"]
        .nunique()
        .rename("n_datasets_same_direction")
        .reset_index()
    )
    out = (
        de.assign(sign=np.sign(de["log2FC"]))
        .merge(counts, on=["cell_type", "contrast", "gene", "sign"], how="left")
        .drop(columns="sign")
    )
    out["n_datasets_same_direction"] = out["n_datasets_same_direction"].fillna(0).astype(int)
    return out
