"""Startup self-check of scanpy's Wilcoxon test against an independent scipy reference (ADR-0013).

A corrupt compiled rank kernel can return wrong ranks without crashing, which would give silently wrong DE
p-values. :func:`wilcoxon_self_check` runs ``sc.tl.rank_genes_groups(method="wilcoxon", tie_correct=True)``, as
:func:`fbr_meta.core.run_de` calls it, on a small fixed array with ties and zeros, in float32 and float64, dense and
CSR, and compares scores and p-values with ranks from ``scipy.stats``, computed separately for each dtype. One gene
holds float64 values that collapse to ties in float32, so a silent float64 -> float32 downcast fails the float64
cases. It draws from its own seeded Generator and leaves the global ``random`` / ``numpy.random`` state untouched.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse, stats

N_GROUP, N_REF, N_GENES = 60, 50, 40  # > 25 cells per group, scanpy's threshold for the normal approximation
N_NEAR_TIE = 20  # cells per group carrying the float32-collapsing near-ties
SEED = 20261225
# scanpy stores scores as float32 (eps ~1.2e-7), so scores get a float32-sized tolerance; p-values are float64.
RTOL_SCORES, RTOL_PVALS, ATOL = 1e-5, 1e-7, 1e-12


class WilcoxonSelfCheckError(RuntimeError):
    """scanpy's Wilcoxon output disagrees with the scipy reference."""


def check_values() -> np.ndarray:
    """The fixed test matrix: rounded gamma draws, so many zeros and ties; no constant gene. The last column is the
    near-tie gene: values 0/2/3 plus ``N_NEAR_TIE`` cells per group within 1e-9 of 1.0 (group above, reference below),
    distinct in float64 but all exactly 1.0 in float32."""
    rng = np.random.default_rng(SEED)
    x = np.round(rng.gamma(0.3, 2.0, size=(N_GROUP + N_REF, N_GENES)), 1)
    x[x < 0.5] = 0.0
    x[:N_GROUP, : N_GENES // 4] += 0.5  # a shifted block, so some genes are strongly significant
    near = rng.choice([0.0, 2.0, 3.0], size=N_GROUP + N_REF)
    k = np.arange(1, N_NEAR_TIE + 1)
    near[:N_NEAR_TIE] = 1.0 + 1e-9 * k
    near[N_GROUP : N_GROUP + N_NEAR_TIE] = 1.0 - 1e-9 * k
    x = np.column_stack([x, near])
    assert (np.ptp(x, axis=0) > 0).all() and (np.ptp(x.astype(np.float32), axis=0) > 0).all()
    return x


def scipy_reference(x: np.ndarray, n_group: int) -> tuple[np.ndarray, np.ndarray]:
    """Tie-corrected Wilcoxon rank-sum z (no continuity correction) and two-sided normal p, per gene."""
    n, m = n_group, x.shape[0] - n_group
    ranks = stats.rankdata(x, axis=0)
    tc = np.array([stats.tiecorrect(ranks[:, j]) for j in range(x.shape[1])])
    z = (ranks[:n].sum(axis=0) - n * (n + m + 1) / 2.0) / np.sqrt(tc * n * m * (n + m + 1) / 12.0)
    p = stats.mannwhitneyu(x[:n], x[n:], alternative="two-sided", method="asymptotic", use_continuity=False).pvalue
    return z, p


def _scanpy_wilcoxon(x: Any) -> tuple[np.ndarray, np.ndarray]:
    import anndata as ad
    import scanpy as sc

    genes = [f"g{j}" for j in range(x.shape[1])]
    obs = pd.DataFrame({"condition": ["A"] * N_GROUP + ["B"] * N_REF}, index=[f"c{i}" for i in range(x.shape[0])])
    adata = ad.AnnData(x, obs=obs, var=pd.DataFrame(index=genes))
    adata.uns["log1p"] = {"base": None}
    sc.tl.rank_genes_groups(adata, "condition", groups=["A"], reference="B", method="wilcoxon", tie_correct=True)
    res = sc.get.rank_genes_groups_df(adata, group="A").set_index("names").reindex(genes)
    return res["scores"].to_numpy(np.float64), res["pvals"].to_numpy(np.float64)


def wilcoxon_self_check() -> dict[str, Any]:
    """Return a summary for ``run_info.json``; raise :class:`WilcoxonSelfCheckError` on any mismatch."""
    base = check_values()
    cases = []
    for dtype in (np.float32, np.float64):
        x = base.astype(dtype)
        # The reference sees exactly the values scanpy is given: float32 near-ties are ties, float64 ones are not.
        z_ref, p_ref = scipy_reference(x.astype(np.float64), N_GROUP)
        assert np.isfinite(z_ref).all() and np.isfinite(p_ref).all()
        for layout in ("dense", "csr"):
            z, p = _scanpy_wilcoxon(sparse.csr_matrix(x) if layout == "csr" else x)
            case = f"{np.dtype(dtype).name}/{layout}"
            bad_z = ~np.isclose(z, z_ref, rtol=RTOL_SCORES, atol=ATOL)  # NaN never counts as close
            bad_p = ~np.isclose(p, p_ref, rtol=RTOL_PVALS, atol=ATOL)
            if bad_z.any() or bad_p.any():
                raise WilcoxonSelfCheckError(
                    f"scanpy's Wilcoxon test disagrees with scipy on the {case} self-check: "
                    f"{_describe(z, z_ref, bad_z, 'score')}; {_describe(p, p_ref, bad_p, 'p-value')}. Its compiled "
                    "rank kernels may be corrupt (ADR-0013); DE results from this environment cannot be trusted. Run "
                    "through scripts/run_all.py, which uses a fresh private Numba cache, or rebuild the environment."
                )
            cases.append(case)
    return {
        "passed": True,
        "cases": cases,
        "n_cells": base.shape[0],
        "n_genes": base.shape[1],
        "rtol_scores": RTOL_SCORES,
        "rtol_pvals": RTOL_PVALS,
    }


def _describe(got: np.ndarray, ref: np.ndarray, bad: np.ndarray, what: str) -> str:
    """Mismatch summary that counts NaNs instead of letting ``nanmax`` hide them."""
    if not bad.any():
        return f"{what}s agree"
    nan = bad & np.isnan(got)
    finite = bad & ~nan
    parts = [f"{int(bad.sum())} of {bad.size} {what}s differ"]
    if nan.any():
        parts.append(f"{int(nan.sum())} NaN where scipy is finite")
    if finite.any():
        parts.append(f"max |diff| {np.abs(got[finite] - ref[finite]).max():.3g}")
    return ", ".join(parts)
