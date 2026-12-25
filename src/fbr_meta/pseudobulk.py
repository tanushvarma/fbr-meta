from __future__ import annotations

import logging
from collections.abc import Sequence
from importlib.metadata import version

import pandas as pd

logger = logging.getLogger(__name__)


def _uses_formula_design() -> bool:
    major, minor = (int(x) for x in version("pydeseq2").split(".")[:2])
    return (major, minor) >= (0, 5)


def run_pseudobulk_deseq(
    counts: pd.DataFrame,
    meta: pd.DataFrame,
    contrasts: Sequence[tuple[str, str]],
    min_total_counts: int,
) -> pd.DataFrame:
    """DESeq2 on library-level pseudobulk counts (genes x samples), design ~ library_set + condition."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    meta = meta.set_index("sample").loc[counts.columns, ["library_set", "condition"]]
    kept = counts[counts.sum(axis=1) >= min_total_counts]
    logger.info("Pseudobulk: %d samples, %d genes after count filter", kept.shape[1], kept.shape[0])

    design = (
        {"design": "~library_set + condition"}
        if _uses_formula_design()
        else {"design_factors": ["library_set", "condition"]}
    )
    dds = DeseqDataSet(counts=kept.T, metadata=meta, quiet=True, **design)
    dds.deseq2()

    frames = []
    for grp, ref in contrasts:
        stats = DeseqStats(dds, contrast=["condition", grp, ref], quiet=True)
        stats.summary()
        res = stats.results_df.rename_axis("gene").reset_index()
        res.insert(0, "contrast", f"{grp}_vs_{ref}")
        frames.append(res)
    return pd.concat(frames, ignore_index=True)
