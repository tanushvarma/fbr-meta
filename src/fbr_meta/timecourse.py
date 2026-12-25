from __future__ import annotations

import logging

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

CATEGORIES = (
    "persistent",
    "resolved",
    "below_detection_late",
    "late",
    "below_detection_early",
    "reversed",
)
LATE_LED = ("late", "below_detection_early")


def classify_timecourse(
    de_early: pd.DataFrame,
    de_late: pd.DataFrame,
    padj_cut: float = 0.05,
    lfc_cut: float = 0.5,
) -> pd.DataFrame:
    """Compare per-contrast DE at two time points; each time point was tested on its own cells.

    persistent: significant at both, same direction. reversed: significant at both, opposite.
    resolved: significant early, tested late but not significant.
    below_detection_late: significant early, not tested late (below the expression filter or absent).
    late: significant late, tested early but not significant.
    below_detection_early: significant late, not tested early.
    Only contrasts tested at both time points are classified.
    """
    shared = set(de_early["contrast"]) & set(de_late["contrast"])
    dropped = (set(de_early["contrast"]) | set(de_late["contrast"])) - shared
    if dropped:
        logger.warning("Time course: skipping contrasts not tested at both time points: %s", sorted(dropped))
    cols = ["contrast", "gene", "log2FC", "p_adj_BH"]
    early = de_early.loc[de_early["contrast"].isin(shared), cols]
    late = de_late.loc[de_late["contrast"].isin(shared), cols]
    m = early.merge(late, on=["contrast", "gene"], how="outer", suffixes=("_early", "_late"))

    tested_e = m["p_adj_BH_early"].notna()
    tested_l = m["p_adj_BH_late"].notna()
    sig_e = (m["p_adj_BH_early"] < padj_cut) & (m["log2FC_early"].abs() >= lfc_cut)
    sig_l = (m["p_adj_BH_late"] < padj_cut) & (m["log2FC_late"].abs() >= lfc_cut)
    same = np.sign(m["log2FC_early"]) == np.sign(m["log2FC_late"])
    m["category"] = np.select(
        [
            sig_e & sig_l & same,
            sig_e & tested_l & ~sig_l,
            sig_e & ~tested_l,
            sig_l & tested_e & ~sig_e,
            sig_l & ~tested_e,
            sig_e & sig_l & ~same,
        ],
        list(CATEGORIES),
        default="not_significant",
    )
    lead = np.where(m["category"].isin(LATE_LED), m["log2FC_late"], m["log2FC_early"])
    m["direction"] = np.sign(np.nan_to_num(lead)).astype(int)
    m["_abs"] = np.abs(np.nan_to_num(lead))
    return m.sort_values(["contrast", "category", "_abs"], ascending=[True, True, False]).drop(columns="_abs")
