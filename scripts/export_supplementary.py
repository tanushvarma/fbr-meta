#!/usr/bin/env python3
"""Regenerate the numbered supplementary tables (and their README) from run_all.py / collect_numbers.py outputs.

Tables S1-S4 are the Primary Label Scenario rows (plus scenario-independent rows) of their source table, with the
``label_scenario`` column dropped so the columns match the published tables. S5 is the full ledger. S6 and S7 are
sensitivity tables and keep every Label Scenario with its ``label_scenario`` column. S8 is the Provenance Audit
summary from ``run_provenance.py`` (required; its scenario annotations are merged only here, never into S6).

Cells are copied as text (never re-parsed as numbers), so an unchanged source gives a byte-identical table."""

from __future__ import annotations

import argparse
import logging
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from fbr_meta.config import label_scenarios, load_config
from fbr_meta.run_manifest import record_outputs, start_time
from fbr_meta.stats import select_label_scenario

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

ROOT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class Table:
    number: str
    filename: str
    source: str  # relative to the results directory
    producer: str  # script that writes ``source``
    primary_only: bool  # True: Primary Label Scenario rows, label_scenario column dropped
    description: str
    optional: bool = False  # skip (with a warning) when the source is absent


TABLES = (
    Table(
        "S1",
        "Table_S1_macrophage_severity_gene_support.csv",
        "robustness/macrophage_severity_gene_support.csv",
        "scripts/run_all.py",
        True,
        "Gene-level support for the candidate macrophage Severity Axis genes across the GSE175889 macrophage "
        "library sets (`Macrophage_sorted`, `CD45_young`, `CD45_old`) and Library-Level Pseudobulk DESeq2.",
    ),
    Table(
        "S2",
        "Table_S2_severity_gene_support_GSE227908_4wk.csv",
        "robustness/severity_gene_support_GSE227908_4wk.csv",
        "scripts/run_all.py",
        True,
        "Directional and significance support for the macrophage and fibroblast candidate Severity Axis genes in "
        "the independent 4-week GSE227908 replicate (`MechStim_vs_Standard`).",
    ),
    Table(
        "S3",
        "Table_S3_implant_vs_saline_macrophage.csv",
        "implant_vs_saline_macrophage.csv",
        "scripts/run_all.py",
        True,
        "Per-library-set log2 fold changes and cross-set agreement counts for every tested macrophage gene across "
        "the GSE175889 `PCL_vs_Saline` and `ECM_vs_Saline` Contrasts.",
    ),
    Table(
        "S4",
        "Table_S4_pathway_enrichment_hallmark.csv",
        "pathway_enrichment_hallmark.csv",
        "scripts/run_all.py",
        True,
        "HCOP-translated MSigDB Hallmark enrichment for the 1-week GSE175889 macrophages and fibroblasts.",
    ),
    Table(
        "S5",
        "Table_S5_numbers_for_manuscript.csv",
        "numbers_for_manuscript.csv",
        "scripts/collect_numbers.py",
        False,
        "Manuscript Number Ledger: every quoted number with its source file, filter and Label Scenario.",
    ),
    Table(
        "S6",
        "Table_S6_label_scenario_summary.csv",
        "robustness/label_scenario_summary.csv",
        "scripts/run_all.py",
        False,
        "Label Scenario sensitivity: per scenario, the severity-gene counts, overlap odds ratios with CIs and "
        "matched-null p-values, implant-vs-saline gene count and pseudobulk hit counts.",
        optional=True,
    ),
    Table(
        "S7",
        "Table_S7_contaminant_source_tipping.csv",
        "robustness/contaminant_source_tipping.csv",
        "scripts/run_all.py",
        False,
        "Contamination sensitivity: Tipping Fraction (smallest contamination fraction at which a severity gene "
        "loses its expected direction) per dataset, gene, mode and Label Scenario; empty = never tips on the grid.",
        optional=True,
    ),
    Table(
        "S8",
        "Table_S8_provenance_audit.csv",
        "provenance/provenance_summary.csv",
        "scripts/run_provenance.py",
        False,
        "Provenance Audit of the GSE175889 deposit (scenario-independent; ADR-0012): GSE138027 Cross-Deposit "
        "Identity, CD45 age audit, Naive Anchor Audit and the four-library audit panels, plus the annotation each "
        "Label Scenario carries. Annotates, never selects, a Label Scenario.",
    ),
)


def read_text_table(path: Path) -> pd.DataFrame:
    """Every cell as the exact source text (no numeric parsing, empty stays empty)."""
    return pd.read_csv(path, dtype=str, keep_default_na=False, na_filter=False)


def export_table(table: Table, results: Path, dest: Path, primary: str) -> int | None:
    src = results / table.source
    if not src.is_file():
        if table.optional:
            logger.warning("Table %s: %s not found; skipped", table.number, src)
            return None
        raise FileNotFoundError(f"Table {table.number}: source {src} not found (run {table.producer} first)")
    df = read_text_table(src)
    if table.primary_only and "label_scenario" in df.columns:
        df = select_label_scenario(df, primary).drop(columns="label_scenario")
    df.to_csv(dest / table.filename, index=False)
    return len(df)


def readme(rows: dict[str, int | None], primary: str) -> str:
    lines = [
        "# Supplementary Tables",
        "",
        "Generated by `scripts/export_supplementary.py` from the pipeline outputs in `results_v3/`; do not edit by",
        "hand. Regenerate after `run_all.py`, `run_provenance.py` and `collect_numbers.py` (see the README's",
        "reproduction steps).",
        "",
        f"Tables marked *primary* hold the Primary Label Scenario (`{primary}`) plus scenario-independent rows, with",
        "the `label_scenario` column dropped; the others keep every Label Scenario.",
        "",
        "| Table | File | Rows | Source (`results_v3/`) | Written by | Scenarios | Description |",
        "| :--- | :--- | ---: | :--- | :--- | :--- | :--- |",
    ]
    for t in TABLES:
        n = rows.get(t.number)
        if n is None:
            continue
        scen = "primary" if t.primary_only else "all"
        cells = [f"**Table {t.number}**", f"`{t.filename}`", f"{n:,}", f"`{t.source}`", f"`{t.producer}`", scen]
        lines.append("| " + " | ".join([*cells, t.description]) + " |")
    return "\n".join(lines) + "\n"


def export_all(results: Path, dest: Path, primary: str) -> dict[str, int | None]:
    dest.mkdir(parents=True, exist_ok=True)
    rows = {t.number: export_table(t, results, dest, primary) for t in TABLES}
    (dest / "README.md").write_text(readme(rows, primary))
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, default=ROOT / "results_v3")
    ap.add_argument("--dest", type=Path, default=ROOT / "manuscript" / "supplementary_tables")
    ap.add_argument("--config", type=Path, default=None)
    args = ap.parse_args()
    since = start_time()
    primary = label_scenarios(load_config(args.config)).primary
    rows = export_all(args.results, args.dest, primary)
    record_outputs(args.results, args.dest, "supplementary", "export_supplementary", since)
    for number, n in rows.items():
        if n is not None:
            logger.info("Table %s: %d rows", number, n)
    logger.info("Supplementary tables written to %s", args.dest)


if __name__ == "__main__":
    main()
