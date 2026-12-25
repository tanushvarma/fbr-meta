---
status: accepted
---

# Provenance Audit Annotates, Never Selects, Label Scenarios

ADR-0010 keeps three Label Scenarios because the six-permutation audit cannot say which `GSE175889` macrophage Library Set is mislabelled. Three public records can bear on it without using any DE, concordance or scenario output: the 2019 deposit of the same sorted macrophages (`GSE138027`, Sommerfeld et al., Sci Immunol 2019), the GEO sample metadata, and the cell counts in Cherry et al. 2021 (PMC9894531) Supplementary Tables 2 and 5. A standalone Provenance Audit (`scripts/run_provenance.py`, after `run_all` and before `collect_numbers`) checks them and only annotates the scenarios. It never selects, reorders or relabels one. `as_deposited` stays the Primary Label Scenario, and only a depositor record can change that (ADR-0010).

The audit has four parts:

- **Cross-Deposit Identity:** a label-blind 3x3 comparison of `GSE138027` libraries against `Macrophage_sorted`. Cell names are reduced to their ACGT barcode core, and genes are matched verbatim. The audit reports three booleans per pair: identical in exact shape, identical apart from all-zero genes, and identical on the intersection.
- **Age audit:** each of the 8 CD45-enriched libraries (GSM5350798-805) gets its GEO `age:` characteristic, its deposited pre-QC and pipeline post-QC cell counts, and its Table 2 and Table 5 counts. The audit adds QC-feasibility flags (`table2_le_pre_qc`, `table5_le_pre_qc`; a table cannot report more cells than were deposited) and classifies each library as `matches_table2_only / table5_only / both / neither`. A library missing from a table is NaN with an explicit `in_table*` flag, never 0. Each condition's young/old pair is also compared across the two tables, same-age and opposite-age (`table2_eq_table5_{same,opposite}_age`, `table2_vs_table5` = `consistent / reversed / partially_reversed / unresolved / neither / unavailable`), and overall as `complete_reversal / partial_reversal / consistent / inconsistent`. Agreement between the tables, or between a table and the deposit, is about record consistency only: it says nothing about the physical age of the mice.
- **Naive Anchor Audit (primary):** in each CD45 set, the deposited Naive library (GSM5350801 old, GSM5350805 young) is gated through the existing per-cell QC and the frozen marker panels. There is no re-clustering, and `run_all` caches are not touched. The audit then ranks that set's ECM, PCL and Saline macrophage pseudobulks by RMSD of uncentred log-CPM to the Naive pseudobulk over shared expressed genes, with centred Pearson as a diagnostic. The expectation is pre-registered: `naive_expectation: Saline` is a stated biological prior, not a record. A set with fewer than `min_gated_cells` (50) gated Naive cells is flagged `low_power`. The fibroblast naive libraries (GSM5350809, GSM5350813) get the same audit as a diagnostic only.
- **Four-library audit panels (diagnostics):** a P(4,3)=24 injection audit of `Macrophage_sorted` {ECM, PCL, Saline} into each CD45 set's {ECM, PCL, Saline, Naive}, and a 4!=24 permutation audit of `CD45_young` against `CD45_old`. Both use the same top-1,000 variable-gene rule as the six-permutation audit, on shared genes only. The injection audit centres on the 3-library subset (primary), so its naive-free rows reproduce the existing six-permutation scores exactly; a test asserts this, and the run records it. 4-library centring is logged as a diagnostic. The young-vs-old audit centres on all 4 libraries.

## Findings from the deposited files (open items of the plan)

- `GSE138027`: one dense genes x cells CSV (`GSE138027_counts.csv.gz`) holds all three libraries: 13,242 genes x 4,374 cells, mouse gene symbols only (no Ensembl IDs), so genes are matched by symbol. Cell names are R-mangled (`X1_<16bp>.1`). The numeric prefix identifies the library: 1 = 2,280 cells, 2 = 341, 3 = 1,753. `GSE138027_metas.csv.gz` gives `Condition` per cell, with ECM = prefix 1, PBS = prefix 2, Synthetic = prefix 3. The audit maps these to `ECM`, `Saline` and `PCL` (`provenance.gse138027.condition_names`). The cells are already filtered (the counts match `Macrophage_sorted`'s 2,280 / 341 / 1,753), not raw droplets. The reviewer's 57,920,508 = 4,374 x 13,242 is this dense matrix, zeros included.
- Cherry Supplementary Table 2 (xlsx) has one row per harvest x age x condition x isolation, with "Cell number after cleaning". Supplementary Table 5 (CSV) is a cluster x library count matrix with columns such as `Ns 1wk ECM Old`, so per-library totals are column sums. **Table 5 has no per-cell barcodes**, so no barcode join is possible. The age audit rests on the counts and the QC-feasibility flags; the barcode-join columns stay NaN. A barcode join would be decisive for GEO deposit vs Table 2 vs Table 5 consistency, but not for the physical age of a mouse.
- The GEO SOFT family file (`GSE175889_family.soft.gz`) gives the `age:` characteristic per GSM. The configured Table 2 age of every CD45 library must agree with it, or the run refuses.

## Rules

- The annotation text depends on the outcome. `sorted_rotated` is annotated "requires an error already present in the 2019 GSE138027 deposit" only when the 3x3 match is `diagonal_identical`. Off-diagonal identity, partial overlap, no overlap, nonzero one-sided genes and incompatible identifiers each get their own stated note. Annotations go to `results_v3/provenance/scenario_annotations.csv` and are merged only into Supplementary Table S8. `run_all` outputs, `label_scenario_summary.csv`, S6, Figure S1 and the existing `audit.*` / `audit_contrast.*` ledger keys stay byte-identical.
- If the anchor contradicts `as_deposited`, the audit reports it and changes nothing. The paper reports the contradiction prominently, and the author asks the depositors.
- The anchor alone never establishes a label. A symmetric distance cannot tell a Naive<->Saline swap from correct labels, and ties or NaN are reported as such.
- The audit is non-circular. `src/fbr_meta/provenance.py` and `scripts/run_provenance.py` import no DE, enrichment or figure module and read no DE, concordance or scenario output. Scenario code never reads provenance. A behavioural test checks that perturbing the provenance config leaves the Label Scenarios unchanged.

## Confounds

Within-set centring cancels additive platform effects. The audit discordance has two possible non-label explanations that survive centring: sorting x condition (FACS-sorted macrophages in `Macrophage_sorted` against in-silico gated macrophages from CD45-enriched libraries) and platform x condition (10x 16-bp barcodes, 13,242 genes, against Drop-seq 12-bp barcodes, 16,367 genes). The gene intersections are 13,242 for the cross-set audits and 16,367 within CD45.

## Considered Options

- Let the anchor or the age audit pick the primary scenario: rejected (D1, D3). Neither is a depositor record, and the anchor rests on a biological prior.
- Add a `provenance_note` column inside `run_all`'s `label_scenario_summary`: rejected. It would change existing outputs and S6. The annotation lives only in the provenance outputs and S8.
- Run the audit inside `run_all`: rejected. The heavy parses are cached separately under `cache/provenance/<key>`, keyed on the input SHAs, the provenance and QC config and `CACHE_SCHEMA_VERSION`, so `run_all` outputs never depend on it.

## Consequences

- This amends ADR-0010. Scenarios now carry a provenance annotation, and the selection rule is unchanged.
- The new inputs are pinned in `data/SHA256SUMS` through a separate `provenance_input_files` list. `run_all`'s `input_files` is unchanged.
- New scenario-independent ledger families: `provenance.GSE138027.*`, `age_audit.*`, `naive_audit.*`. Supplementary Table S8 and the provenance outputs are required release files.
- Triggers to revisit: a depositor record of the labels or of the library-to-mouse mapping, or evidence of a partial age swap at the deposit level (an age audit where some but not all CD45 libraries match the other cohort's counts).
