# Foreign-Body Response (FBR) scRNA-seq Cross-Study Reanalysis

Within-study reanalysis and cross-study directional comparison of macrophage and fibroblast transcriptional programs across implanted mouse biomaterial scaffolds.

## Language

### Cohorts & Experimental Design

**Foreign-Body Response (FBR)**:
The host immune and fibrotic tissue reaction to an implanted biomaterial scaffold, governed primarily by infiltrating macrophages and activated fibroblasts.
_Avoid_: Rejection, inflammation (when referring to the full encapsulation response)

**Primary Discovery Study**:
`GSE175889` (Cherry et al., 2021), the anchor mouse muscle-defect cohort comparing synthetic polycaprolactone (PCL), decellularized extracellular matrix (ECM), and saline control at 1 week and 6 weeks.
_Avoid_: Main dataset, training set, reference cohort

**External Validation Study**:
An independent public mouse biomaterial scRNA-seq cohort analyzed separately: `GSE227908` (mechanically stimulated vs. standard silicone) tests directional replication on the Severity Axis; `GSE203099` (sponge, silk) only checks the Cluster-Level Annotation against author labels (ADR-0009).
_Avoid_: Test set, secondary dataset

**Library Set**:
A matched trio of condition libraries sequenced within one sorting or age cohort of `GSE175889` (`Fibroblast_sorted`, `Macrophage_sorted`, `CD45_young`, `CD45_old`, or `Fibroblast_sorted_6wk`).
_Avoid_: Batch, replicate group, sample pack

**Contrast**:
An ordered pairwise comparison `<group>_vs_<reference>` (such as `ECM_vs_PCL` or `MechStim_vs_Standard`) evaluated within a single study and cell type, where positive `log2FC` indicates higher expression in `<group>`.
_Avoid_: Comparison, pair, differential test

### Cross-Study Axes

**Implant-vs-Saline Genes**:
Macrophage genes significant in the same direction in both `PCL_vs_Saline` and `ECM_vs_Saline` within at least `implant_vs_saline.min_library_sets` (2) of the three `GSE175889` macrophage Library Sets, each of which has its own saline library (ADR-0008). A within-study result, not a cross-study axis.
_Avoid_: Implant-vs-control axis, cross-study recurrence, baseline axis, surgery effect

**Severity Axis**:
The cross-study directional axis aligning more-fibrotic vs. less-fibrotic implants across independent models: inverted `ECM_vs_PCL` (i.e., PCL over ECM in `GSE175889`) paired with `MechStim_vs_Standard` (in `GSE227908`).
_Avoid_: Fibrosis score, synthetic axis

**Cross-Study Recurrence**:
The count of distinct studies and contrasts in which a gene passes significance and effect-size cutoffs in the same signed direction along an axis.
_Avoid_: Overlap count, replication score

**Within-Study Concordance**:
The number of `GSE175889` Library Sets in which a gene reaches significance in the same direction for a given cell type and Contrast.
_Avoid_: Consistency, reproducibility count

### Cell States & Programs

**Cluster-Level Annotation**:
Assignment of each Leiden cluster to its highest-scoring lineage from curated marker panels (or `Unassigned` when all cluster mean scores are non-positive).
_Avoid_: Cell typing, automated labeling

**Transcriptional Program**:
A curated module of macrophage or fibroblast state genes (such as `mac_type2`, `mac_type17_response`, `fib_myofibroblast`, `fib_remodeling`) scored per cell and summarized by condition.
_Avoid_: Signature, gene list, pathway

**Monocyte-Filtered Macrophage Subset**:
The purified `Macrophage_sorted` subset excluding cells whose `mac_monocyte_like` score is above a cutoff (each of `robustness.monocyte_thresholds` in `config.yaml`: 0, 0.25 and 0.5), used to verify that macrophage DE is not confounded by infiltrating monocytes.
_Avoid_: Clean macrophages, pure macs

**Library-Level Pseudobulk**:
Aggregated raw gene counts summed per `(Library Set, condition)` sample across `GSE175889` macrophage sets (`Macrophage_sorted`, `CD45_young`, `CD45_old`) for negative-binomial modeling (`~ library_set + condition`).
_Avoid_: Pooled counts, bulk collapse

### Longitudinal & Robustness Audits

**Time-Course Trajectory**:
Classification of each fibroblast gene's 1-week vs. 6-week status for a Contrast into `persistent` (significant both, same sign), `resolved` (significant at 1 week; tested at 6 weeks but not significant), `below_detection_late` (significant at 1 week; not tested at 6 weeks because it fell below the expression filter or was absent), `late` (significant at 6 weeks; tested at 1 week but not significant), `below_detection_early` (significant at 6 weeks; not tested at 1 week), `reversed` (significant both, opposite sign), or `not_significant`. Below-detection genes are never counted as resolved or late.
_Avoid_: Temporal cluster, dynamics label

**Hallmark Enrichment**:
One-sided Fisher over-representation of significant up- or down-regulated genes against MSigDB Hallmark sets translated to mouse symbols through the pinned HCOP table (ADR-0007), within the tested-gene universe.
_Avoid_: GSEA, GO enrichment

**Label Permutation Audit**:
Evaluation of all six condition-label permutations between `Macrophage_sorted` and each CD45-enriched Library Set (`CD45_young`, `CD45_old`) using within-set centered log-CPM profiles to verify condition-label identity.
_Avoid_: Swap check, sanity permutation

**Label Scenario**:
One assignment of condition labels to the `GSE175889` macrophage Library Sets under which every label-dependent analysis is run: `as_deposited`, `cd45_rotated` or `sorted_rotated` (ADR-0010).
_Avoid_: Corrected labels, fixed labels, relabelling

**Primary Label Scenario**:
The Label Scenario that supplies the main figures and headline numbers; `as_deposited` unless depositor records say otherwise.
_Avoid_: True labels, default labels

**Pipeline Version**:
The generation of analysis code that produced a results set: v1 is the archival standalone scripts (`results/`), v2 the first package import (`results_v2/`, superseded), and v3 the current config-driven package run (`results_v3/`), the only version manuscript numbers may cite.
_Avoid_: Unqualified "the results", "new/old pipeline"

**Manuscript Number Ledger**:
`results_v3/numbers_for_manuscript.csv`, the programmatically collected table mapping every quantitative claim quoted in the manuscript back to its generating pipeline artifact.
_Avoid_: Stats table, summary CSV

### Contamination Sensitivity

**Contaminant-Source Sensitivity Bound**:
How far each severity gene's effect would move if a stated fraction of each macrophage's counts came from a neutrophil source profile; a sensitivity bound, not a measurement of ambient RNA (ADR-0011).
_Avoid_: Ambient correction, decontamination, soup removal

**Anchor Markers**:
Neutrophil-specific genes, disjoint from the severity genes and not expressed by macrophages, used to estimate a library's plausible contamination fraction.
_Avoid_: Neutrophil panel (that is the annotation panel), contamination markers

**Tipping Fraction**:
The smallest contamination fraction at which a severity gene loses its expected direction.
_Avoid_: Breakdown point, survival threshold

### Provenance Audit

**Provenance Audit**:
The standalone stage (`scripts/run_provenance.py`) that checks the `GSE175889` macrophage labels against independent public records: the `GSE138027` deposit, GEO sample metadata, and Cherry et al. 2021 Supplementary Tables 2 and 5. It annotates Label Scenarios and never selects, reorders or relabels one (ADR-0012).
_Avoid_: Label correction, label verification, provenance fix

**Cross-Deposit Identity**:
Whether a `GSE138027` library and a `Macrophage_sorted` library carry the same count matrix, tested label-blind across all 3x3 pairs on ACGT barcode cores and verbatim gene names. Reported at three levels: exact shape, modulo all-zero genes, and on the intersection.
_Avoid_: Duplicate check, overlap, same data

**Naive Anchor Audit**:
A ranking of a Library Set's ECM, PCL and Saline libraries by distance (uncentred log-CPM RMSD) to that set's own deposited Naive library, against the pre-registered prior that Saline is closest. The audit is an anchor, never an identification: the distance is symmetric, so it cannot tell a Naive<->Saline swap from correct labels.
_Avoid_: Naive check, ground truth, control alignment

**Four-Library Audit Panel**:
A diagnostic label audit over a CD45 set's four libraries (ECM, PCL, Saline, Naive). It is either the P(4,3)=24 injection of `Macrophage_sorted`'s trio into the four, or the 4!=24 permutation of `CD45_young` against `CD45_old`. It is distinct from the trio-based Library Set and its six-permutation Label Permutation Audit, which it reproduces exactly on the naive-free subset.
_Avoid_: Extended audit, 24-way audit (ambiguous between the two panels)
