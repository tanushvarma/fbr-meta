#!/usr/bin/env python3
"""Draw manuscript figures and draft legends from run_all.py and collect_numbers.py outputs."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import pandas as pd

from fbr_meta.config import DEFAULT_CONFIG, LabelScenarios, label_scenarios, load_config
from fbr_meta.figures import figure1, figure2, figure3, figure_s1, figure_s2
from fbr_meta.run_manifest import record_outputs, sha256_file, start_time

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logging.getLogger("fontTools").setLevel(logging.WARNING)
logger = logging.getLogger(__name__)


def relabelling_text(mapping: dict[str, str]) -> str:
    """``{deposited: scenario}`` -> "deposited ECM read as PCL, PCL as Saline, ..." (identity entries omitted)."""
    moved = [(dep, new) for dep, new in mapping.items() if dep != new]
    if not moved:
        return "labels unchanged"
    head, *rest = moved
    return ", ".join([f"deposited {head[0]} read as {head[1]}", *(f"{d} as {n}" for d, n in rest)])


def scenario_text(ls: LabelScenarios, scenario: str) -> str:
    """Plain-language Figure S2 description of ``scenario``, derived from ``ls.condition_map`` (ADR-0010) so the
    legend cannot drift from the relabelling the analyses actually apply."""
    if scenario == "as_deposited":
        return "condition labels as deposited"
    groups = (("the sorted set", (ls.sorted_set,)), ("the CD45-enriched sets", ls.cd45_sets))
    parts = []
    for label, sets in groups:
        maps = {tuple(ls.condition_map(s, scenario).items()) for s in sets}
        if len(maps) != 1:
            raise ValueError(f"{scenario}: library sets {sets} are relabelled differently; describe them separately")
        mapping = dict(next(iter(maps)))
        mapping = {c: mapping[c] for c in ls.rotation}  # read in config condition order
        if any(dep != new for dep, new in mapping.items()):
            parts.append(f"{label} relabelled ({relabelling_text(mapping)})")
    if not parts:
        return "condition labels as deposited"
    text = " and ".join(parts)
    if any(ls.condition_map(ls.sorted_set, scenario)[c] != c for c in ls.rotation):
        text += ", which changes the severity axis itself"
    return text


def scenario_value(numbers: pd.DataFrame, base_key: str, scenario: str) -> str:
    """Ledger value of ``base_key`` under ``scenario``, resolved by the row's ``label_scenario`` (not by the key
    suffix, which depends on which scenario is primary)."""
    keys = {base_key, f"{base_key}.{scenario}"}
    hit = numbers[numbers["key"].isin(keys) & (numbers["label_scenario"].astype(str) == scenario)]
    return str(hit["value"].iloc[0]) if not hit.empty else "NA"


def figure_s2_legend(numbers: pd.DataFrame, ls: LabelScenarios) -> str:
    """Figure S2 legend describing only the scenarios present in the ledger's scenario summary, in config order."""
    scenarios, primary = list(ls.scenarios), ls.primary
    if "label_scenario" not in numbers.columns:
        return ""
    present = set(numbers.loc[numbers["key"].str.startswith("scenario."), "label_scenario"].astype(str))
    shown = [s for s in scenarios if s in present]
    if not shown:
        return ""

    def name(s: str) -> str:
        label = s.replace("_", " ")
        return f"{label} (primary)" if s == primary else label

    described = "; ".join(f"{name(s)}, {scenario_text(ls, s)}" for s in shown)
    counts = "; ".join(
        f"{name(s)}: {scenario_value(numbers, 'scenario.severity.Macrophage.n_up', s)} up, "
        f"{scenario_value(numbers, 'scenario.severity.Macrophage.n_down', s)} down, "
        f"{scenario_value(numbers, 'scenario.severity.Macrophage.n_reference_genes_kept', s)} as-deposited "
        "severity genes retained"
        for s in shown
    )
    return f"""
**Supplementary Figure S2. Label Scenario sensitivity of the macrophage severity axis (GSE175889).**
Every label-dependent analysis was repeated under {len(shown)} Label Scenario{"s" if len(shown) != 1 else ""}: {described}. (A) Status of each as-deposited severity gene (up, down, or no longer a severity gene) under each scenario ({counts}). (B) Severity-axis overlap odds ratio with GSE227908 (Haldane-corrected, Woolf 95% CI) per scenario and direction. Rotated scenarios are sensitivity analyses, not corrected labels; concordance with GSE227908 is reported for every scenario and was not used to choose one.
"""


def legends(numbers: pd.DataFrame, padj: float, lfc: float, ls: LabelScenarios) -> str:
    v = numbers.set_index("key")["value"].to_dict()

    def get(key: str) -> str:
        return str(v.get(key, "NA"))

    def tc(contrast: str, cat: str) -> str:
        return get(f"timecourse.{contrast}.{cat}")

    sig = f"FDR < {padj} and |log2 fold change| >= {lfc}"
    fib = "Fibroblast results rest on one library per condition with no library-level test and are exploratory."
    mac_cond = "Macrophage results from the sorted 10x library set are conditional pending depositor confirmation of GSE175889 sample labels."
    return f"""# Figure Legends

*All reported values derive from `results_v3/numbers_for_manuscript.csv` (Supplementary Table S5). Cell-level p-values come from one library per condition and are used for within-study ranking only.*

**Figure 1. Material-dependent macrophage and fibroblast programs one week after implantation (GSE175889).**
(A) Mean module scores for four macrophage programs in sorted macrophages (10x Chromium, separately published cohort) across saline, PCL, and ECM conditions; dot size indicates the fraction of cells with score > 0. (B) Differential expression between ECM and PCL sorted macrophages; colored points meet {sig} (*Retnla* log2 fold change +{get("mac.ECM_vs_PCL.Retnla.log2FC")}, {get("mac.ECM_vs_PCL.Retnla.pct_ECM")}% vs. {get("mac.ECM_vs_PCL.Retnla.pct_PCL")}% of cells). The y-axis (-log10 FDR) is capped at 300 because cell-level Wilcoxon FDR values underflow to 0 for the most extreme genes. {mac_cond} (C) HCOP-translated MSigDB Hallmark gene sets enriched among fibroblast genes upregulated in PCL ({get("fib.PCL_vs_Saline.n_up")} of {get("fib.PCL_vs_Saline.n_DE")} DE genes) or ECM ({get("fib.ECM_vs_Saline.n_up")} of {get("fib.ECM_vs_Saline.n_DE")} DE genes) relative to saline (one-sided Fisher's exact test with Benjamini-Hochberg correction; numbers in parentheses denote overlapping genes; dashed line, FDR = 0.05). {fib}

**Figure 2. Cross-study fibrosis severity comparison across two independent implant models.**
Log2 fold changes for PCL over ECM (GSE175889 sorted macrophages/fibroblasts, 1 week) plotted against mechanically stimulated over standard silicone (GSE227908, 2 weeks) in (A) macrophages and (B) fibroblasts. Highlighted genes meet {sig} in the same direction in both studies: macrophages, {get("severity.Macrophage.n_up_both")} up and {get("severity.Macrophage.n_down_both")} down; fibroblasts, {get("severity.Fibroblast.n_up_both")} up and {get("severity.Fibroblast.n_down_both")} down. Leader lines tie each gene label to its exact coordinate. Genome-wide Spearman rho is {get("severity.Macrophage.spearman_all_genes")} (macrophages, {get("severity.Macrophage.n_genes_shared")} genes) and {get("severity.Fibroblast.spearman_all_genes")} (fibroblasts, {get("severity.Fibroblast.n_genes_shared")} genes); upregulated overlap odds ratio is {get("severity.Macrophage.overlap_up_odds_ratio")} (95% CI {get("severity.Macrophage.overlap_up_or_ci95")}; matched-null {get("severity.Macrophage.overlap_up_null_or")}) in macrophages and {get("severity.Fibroblast.overlap_up_odds_ratio")} (95% CI {get("severity.Fibroblast.overlap_up_or_ci95")}; matched-null {get("severity.Fibroblast.overlap_up_null_or")}) in fibroblasts. {mac_cond} External support and reversals across other GSE175889 libraries and the 4-week GSE227908 replicate are detailed in Supplementary Tables S1–S2. {fib}

**Figure 3. Persistence of fibroblast responses from 1 to 6 weeks (GSE175889).**
Each time point was tested separately against its own time-matched saline control. (A) Genes classified as persistent (significant at both time points, same direction), no longer significant at 6 weeks (significant at 1 week, tested but not significant at 6 weeks), late (significant at 6 weeks, tested but not significant at 1 week), or reversed for each contrast; hatched segments show genes significant at one time point that fell below the 10% expression filter at the other and were not tested there. PCL vs. saline: {tc("PCL_vs_Saline", "persistent")} persistent, {tc("PCL_vs_Saline", "resolved")} no longer significant at 6 weeks, {tc("PCL_vs_Saline", "below_detection_late")} below detection at 6 weeks; ECM vs. saline: {tc("ECM_vs_Saline", "persistent")} persistent, {tc("ECM_vs_Saline", "resolved")} no longer significant at 6 weeks, {tc("ECM_vs_Saline", "below_detection_late")} below detection at 6 weeks. (B) 1-week versus 6-week log2 fold changes for PCL vs. saline; labeled genes are persistent. {fib}

**Supplementary Figure S1. Discordance between sorted and CD45-enriched macrophage libraries in GSE175889.**
(A) Pairwise Spearman correlation of macrophage log2 fold changes between library sets for each contrast. The sorted macrophage set (10x Chromium) originates from a separate, previously published experiment, whereas the young and old CD45-enriched sets (Drop-seq) also differ in host age. (B) All six condition-label permutations between the sorted library set and each CD45-enriched library set, ranked by mean Spearman rho of within-set centered log-CPM profiles (deposited identity mapping shaded). Even the highest-ranked permutation achieves only modest mean rho (0.21–0.30), providing weak evidence for any single mapping without depositor confirmation.

""" + figure_s2_legend(numbers, ls)


def verify_config(out: Path, config_path: Path) -> None:
    """Refuse to draw from a run made with a different config (thresholds and scenarios would not match its
    outputs), as run_provenance.py does."""
    info_path = out / "run_info.json"
    if not info_path.is_file():
        raise SystemExit(f"No run_info.json in {out}: run run_all.py first")
    if json.loads(info_path.read_text()).get("config_sha256") != sha256_file(config_path):
        raise SystemExit(f"{config_path} is not the config run_all used for {out} (config_sha256 mismatch)")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("results_v3"))
    ap.add_argument("--config", type=Path, default=None)
    args = ap.parse_args()
    since = start_time()
    config_path = args.config or DEFAULT_CONFIG
    verify_config(args.out, config_path)
    cfg = load_config(config_path)
    padj, lfc = float(cfg["de"]["padj_cut"]), float(cfg["de"]["lfc_cut"])
    fig_dir = args.out / "figures"
    ls = label_scenarios(cfg)
    primary = ls.primary  # main figures show the Primary Label Scenario only

    written = figure1(args.out, fig_dir, padj, lfc, scenario=primary)
    written += figure2(args.out, fig_dir, scenario=primary)
    written += figure3(args.out, fig_dir)
    written += figure_s1(args.out, fig_dir, scenario=primary)
    written += figure_s2(args.out, fig_dir)

    numbers_path = args.out / "numbers_for_manuscript.csv"
    if not numbers_path.is_file():
        raise SystemExit(f"{numbers_path} not found; run scripts/collect_numbers.py first")
    legends_path = fig_dir / "legends.md"
    legends_path.write_text(legends(pd.read_csv(numbers_path), padj, lfc, ls))
    written.append(legends_path)
    logger.info("Figures and legends written to %s", fig_dir)
    # Allowlist: exactly the files this invocation wrote, never another producer's from the same floored second.
    record_outputs(args.out, args.out, "results", "make_figures", since, only=written)


if __name__ == "__main__":
    main()
