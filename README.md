# fbr-meta

This repository publishes the analysis code, result tables, and figures for a single-author bioRxiv preprint by Tanush Varma (*Assessing the robustness of macrophage and fibroblast transcriptional responses across public single-cell datasets of biomaterial implantation*). It reanalyzes three public mouse single-cell RNA sequencing cohorts of the foreign body response using one uniform within-study workflow, without merging count matrices across studies, to test which macrophage and fibroblast transcriptional differences replicate, depend on sample labels, or reverse across libraries, time points, and implant models.

## At a glance

| Aspect | Summary |
| --- | --- |
| **Question** | Which macrophage and fibroblast transcriptional programs separate synthetic polycaprolactone (PCL) from decellularized extracellular matrix (ECM) within a study, hold across chemical (PCL vs. ECM) and mechanical (stimulated vs. standard silicone) fibrosis models without batch integration, and persist in fibroblasts from 1 to 6 weeks? |
| **Data** | Three public murine scRNA-seq cohorts from NCBI GEO analyzed separately: [GSE175889](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175889) (quadriceps muscle injury: saline, PCL, ECM at 1 week; fibroblasts at 6 weeks; plus naive libraries and 2019 deposit [GSE138027](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138027) for provenance), [GSE203099](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203099) (peritoneal-wall sponge and silk at 2 weeks plus control, used only for annotation validation and control auditing), and [GSE227908](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227908) (standard vs. mechanically stimulated silicone at 2 weeks and 4 weeks). |
| **Main findings** | 1. **Control tissue mismatch quantified in GSE203099:** the control library (`GSM6153772`) contains 7,380 macrophages but only 4 fibroblasts, compared with 2,424 in sponge and 942 in silk. 2. **Unresolved sample-identity discordance in GSE175889:** macrophage fold changes anti-correlate between 2019 10x Chromium sorted macrophages and 2021 Drop-seq CD45-enriched libraries (PCL vs. saline Spearman rho = -0.584 young, -0.597 old; ECM vs. saline rho = -0.343 young, -0.227 old), with 0 genes agreeing across all three library sets. 3. **Label-conditional 37-gene macrophage overlap:** aligning PCL vs. ECM (1 week) with stimulated vs. standard silicone (2 weeks) yields 28 upregulated and 9 downregulated candidate genes under deposited labels, but only 2 of 37 genes remain when sorted-set labels are rotated, and external libraries plus 4-week silicone data show mixed support and frequent reversals. 4. **No replicated fibroblast axis and limited 6-week persistence:** fibroblast cross-study correlation is negative (rho = -0.113) with 4 of 6 candidate genes reversing at 4 weeks, and most exploratory 1-week fibroblast DE genes in GSE175889 no longer meet thresholds at 6 weeks (PCL retains 112 persistent genes vs. 39 in ECM). |
| **Main caveat** | Every public cohort analyzed here deposits one sequencing library per experimental condition rather than separate libraries for individual animals. Cell-level p-values are used for within-study ranking only, every fibroblast analysis is exploratory, and all claims relying on GSE175889 sorted macrophages remain conditional on deposited labels while platform/cohort and condition remain partly confounded. |

## Contents

- [Background](#background)
- [Key findings](#key-findings)
- [The GSE175889 sample-identity question](#the-gse175889-sample-identity-question)
- [Datasets](#datasets)
- [Methods in detail](#methods-in-detail)
- [How to interpret and reuse the gene lists](#how-to-interpret-and-reuse-the-gene-lists)
- [Repository layout](#repository-layout)
- [Install](#install)
- [Data download](#data-download)
- [Run](#run)
- [Output files](#output-files)
- [Reproducibility](#reproducibility)
- [Limitations](#limitations)
- [Development](#development)
- [Citation](#citation)
- [License](#license)
- [Contact](#contact)

## Background

### The foreign body response and the materials compared

Implanted biomaterials trigger a foreign body response (FBR) that starts with acute protein adsorption and myeloid cell recruitment and progresses to chronic macrophage activation, myofibroblast accumulation, and collagenous encapsulation ([Anderson et al. 2008](https://doi.org/10.1016/j.smim.2007.11.004); [Veiseh and Vegas 2019](https://doi.org/10.1016/j.addr.2019.08.010)). That fibrotic capsule often impairs biosensors, drug-delivery depots, and cell-encapsulation devices.

Material chemistry and mechanical loading shift this response in different ways across published murine models:

- **PCL vs. ECM scaffolds in quadriceps muscle injury ([GSE175889](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175889); [Cherry et al. 2021](https://doi.org/10.1038/s41551-021-00770-5), incorporating sorted macrophages from [Sommerfeld et al. 2019](https://doi.org/10.1126/sciimmunol.aax4783)):** Decellularized extracellular matrix (ECM) scaffolds build a pro-regenerative T helper 2 and Type 2 macrophage microenvironment ([Sadtler et al. 2016](https://doi.org/10.1126/science.aad9272)), whereas synthetic polycaprolactone (PCL) scaffolds drive an interleukin-17-mediated fibrotic response marked by senescent stromal cells and inflammatory myeloid cells ([Chung et al. 2020](https://doi.org/10.1126/scitranslmed.aax3799); [Sommerfeld et al. 2019](https://doi.org/10.1126/sciimmunol.aax4783)). Saline serves as the injury control.
- **Standard vs. mechanically stimulated silicone implants ([GSE227908](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227908); [Padmanabhan et al. 2023](https://doi.org/10.1038/s41551-023-01091-5)):** Subcutaneous silicone capsules with added mechanical stimulation model human-scale tissue forces and produce a more fibrotic capsule than standard unstimulated silicone.
- **Sponge and silk implants on the peritoneal wall ([GSE203099](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203099); [Kim et al. 2022](https://doi.org/10.1016/j.jid.2022.06.014); anatomical site reported by [Liang et al. 2024](https://doi.org/10.3390/biology13070540)):** Sponge and silk foreign bodies were profiled at 2 weeks alongside a control library (`GSM6153772`). Neither Kim et al. nor Liang et al. ranks sponge against silk by fibrosis severity, so GSE203099 is not placed on the cross-study comparison and is used only to validate cell-type annotation and audit control composition.

### Key terms defined

- **scRNA-seq (single-cell RNA sequencing):** A measurement technique that counts RNA transcripts inside thousands of individual cells from a tissue sample, allowing cell types such as macrophages and fibroblasts to be separated computationally before comparing experimental conditions.
- **Pseudobulk:** Summing the raw RNA counts of all cells belonging to one cell type within each sequencing library to create one bulk-like profile per library, then fitting a differential expression model across libraries (here using `PyDESeq2` across GSE175889's three macrophage library sets) instead of treating individual cells as independent replicates.
- **Severity axis:** An explicit working assumption that aligns two different implant contrasts in the same direction so positive log2 fold change represents the more fibrotic condition: synthetic PCL over pro-regenerative ECM at 1 week in muscle injury (GSE175889, a chemical contrast where ECM is pro-regenerative rather than merely less fibrotic) paired with mechanically stimulated over standard silicone at 2 weeks subcutaneously (GSE227908, a mechanical-force contrast).
- **Label scenario:** A sensitivity analysis that reruns every label-dependent calculation in GSE175889 under an alternative assignment of condition labels (`ECM`, `PCL`, `Saline`). The repository evaluates three scenarios side by side (`as_deposited` as primary, CD45 sets rotated, and sorted set rotated). Label scenarios test how sensitive a result is to sample labels; they are never treated as corrected labels.

### Why the studies are not merged

Earlier meta-analysis work ([Liang et al. 2024](https://doi.org/10.3390/biology13070540)) merged these public cohorts into a shared latent space using batch integration to catalog macrophage and fibroblast subclusters and ligand-receptor networks, and noted in Section 3.1 that the GSE203099 control contains thioglycollate-elicited peritoneal macrophages before excluding it.

Batch integration carries real risks when cohorts are small and heterogeneous. Pooling raw counts across laboratories, anatomical sites (quadriceps muscle, peritoneal wall, subcutaneous capsule), time points (1, 2, 4, and 6 weeks), and droplet platforms (10x Chromium with 16-nt barcodes vs. Drop-seq with 12-nt barcodes) can mask study-level metadata issues and blur condition effects.

Experimental design creates a second constraint. Each of the three public cohorts deposits only one sequencing library per experimental condition rather than separate sequencing libraries for individual animals. Even when tissue from multiple mice is pooled into one library (for example, GSE227908 deposits four sequencing libraries built from tissue of 20 mice), animal-to-animal variance stays inseparable from library-level technical variance. Treating individual cells as independent replicates produces pseudoreplication and inflated false discovery rates ([Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2); [Zimmerman et al. 2021](https://doi.org/10.1038/s41467-021-21038-1)).

This project keeps every study, platform, and library set separate. Differential expression is computed within each library set, and only fold-change directions and overlap statistics are compared across studies. Keeping libraries separate makes it possible to inspect control composition, library-to-library discordance, and reversals across external sets and time points directly.

## Key findings

The numbers below come from the result tables in `results_v3/`; those quoted in the manuscript are collected in a 757-entry ledger (`results_v3/numbers_for_manuscript.csv`, also Supplementary Table S5). Cell-level p-values come from one sequencing library per condition and are used for within-study ranking only.

### 1. Control composition and external lineage-annotation validation (GSE203099)

Uniform quality control and cluster-level marker scoring across the three GEO series recovered macrophage and fibroblast populations spanning 84 to 7,380 cells per condition across tested populations (318 to 3,264 cells per condition in the sorted GSE175889 sets, excluding the 4 fibroblasts in the GSE203099 control; `results_v3/cell_proportions_by_condition.csv`). Scoring a mural marker panel (`Rgs5, Kcnj8, Notch3, Myh11`) alongside the other lineage panels separated mural clusters from fibroblasts in 1-week sorted fibroblasts (106 ECM, 123 PCL, and 107 saline mural cells, leaving 1,728, 1,441, and 1,773 fibroblasts), 6-week sorted fibroblasts (61 ECM, 222 PCL, and 66 saline mural cells, leaving 2,424, 3,264, and 2,038 fibroblasts), and `CD45_old` (8 ECM, 28 PCL, and 33 saline mural cells; `results_v3/robustness/mural_reassignment.csv`).

In GSE203099, pipeline lineage assignments closely matched the original authors' `Initial_clustering` labels:

- **Fibroblasts:** 3,182 of 3,370 cells concordant
- **Neutrophils:** 1,865 of 1,890 cells concordant
- **Endothelial cells:** 1,345 of 1,467 cells concordant
- **T/NK cells:** 1,016 of 1,019 cells concordant
- **B cells:** 756 of 761 cells concordant
- **Combined myeloid cluster:** cleanly separated into macrophages (14,265 of 14,343), monocytes (3,387 of 3,434), and dendritic cells (5,038 of 5,079)

[Liang et al. (2024)](https://doi.org/10.3390/biology13070540) (Section 3.1) already recognized that the GSE203099 control library (`GSM6153772`) consists of thioglycollate-elicited peritoneal macrophages and excluded it. This audit quantifies the stromal shortage: `GSM6153772` contains **7,380 macrophages** and only **4 fibroblasts**, compared with **2,424 fibroblasts** in sponge and **942 fibroblasts** in silk. That absence of stromal cells confirms why `GSM6153772` cannot serve as a tissue-matched control for peritoneal-wall implants. In the additional 4-week GSE227908 comparison, annotation recovered 3,593 standard vs. 675 mechanically stimulated macrophages and 3,534 standard vs. 408 mechanically stimulated fibroblasts.

### 2. Acute material-divergent programs in PCL vs. ECM scaffolds at 1 week (GSE175889)

![Material-dependent macrophage and fibroblast programs at 1 week in GSE175889](results_v3/figures/figure1_material_programs.png)

*Figure 1 (`results_v3/figures/figure1_material_programs.png`). (A) Mean module scores for four macrophage programs in 1-week sorted macrophages across saline, PCL, and ECM; dot size shows the fraction of cells with score > 0. (B) ECM vs. PCL differential expression in sorted macrophages (colored points meet FDR < 0.05 and |log2FC| >= 0.5; y-axis capped at 300 where cell-level FDR underflows to 0). Macrophage sorted-set results are conditional on deposited labels. (C) HCOP-translated MSigDB Hallmark gene sets enriched among fibroblast genes upregulated in PCL (262 of 528 DE genes) or ECM (178 of 320 DE genes) vs. saline (dashed line, FDR = 0.05). Fibroblast results come from one sequencing library per condition and are exploratory.*

Conditional on the deposited GSE175889 sorted-macrophage labels (10x Chromium, separately published 2019 cohort from [Sommerfeld et al. 2019](https://doi.org/10.1126/sciimmunol.aax4783)), direct ECM vs. PCL comparison separated a pro-inflammatory PCL state from a Type 2 ECM state (`results_v3/DE_all_genes_all_datasets.csv`):

- **Higher in PCL:** `Spp1` (log2FC = -1.99, 98.7% vs. 59.1% of cells) and `Il1b` (log2FC = -1.96, 62.2% vs. 17.8%)
- **Higher in ECM:** `Retnla` (log2FC = +5.70, 78.4% vs. 2.6% of cells), `Mgl2` (+1.82, 41.4% vs. 5.2%), `Cd163` (+1.62, 24.5% vs. 7.0%), and `Mrc1` (+1.29, 89.6% vs. 71.9%)

HCOP-translated MSigDB Hallmark enrichment across 1-week sorted macrophages produced 58 significant hits (FDR < 0.05; `results_v3/pathway_enrichment_hallmark.csv`, `manuscript/supplementary_tables/Table_S4_pathway_enrichment_hallmark.csv`, conditional on sorted labels). Top hits included TNF-alpha signaling via NF-kB (35 genes, FDR = 1.22 x 10^-18) and IFN-gamma response (28 genes, FDR = 2.59 x 10^-13) enriched in saline relative to ECM, alongside inflammatory response (21 genes, FDR = 1.76 x 10^-8) and complement (21 genes, FDR = 1.76 x 10^-8) enriched in PCL relative to ECM.

In exploratory 1-week sorted fibroblasts (one Drop-seq library per condition), PCL yielded more differentially expressed genes vs. saline than ECM: **528** in PCL vs. saline (262 upregulated), **320** in ECM vs. saline (178 upregulated), and **123** in ECM vs. PCL. Three checks tested whether these counts were technical artifacts:

- **Equal-cell downsampling (30 repeats):** PCL vs. saline at n = 1,441/group gave a median of 533 DE genes (IQR 530-535); ECM vs. saline at n = 1,728/group gave a median of 321 DE genes (IQR 319-323), showing library-size differences did not create the gap (`results_v3/robustness/downsampling_de_stability.csv`).
- **Non-cycling fibroblast subset (cell-cycle score <= 0):** Retained 472 of 528 DE genes in PCL vs. saline, 293 of 320 in ECM vs. saline, and 114 of 123 in ECM vs. PCL (`results_v3/robustness/fibroblast_noncycling_DE.csv`).
- **Pathway enrichment and threshold-free activity inference:** Hallmark enrichment yielded 58 significant fibroblast hits (FDR < 0.05; `Table_S4_pathway_enrichment_hallmark.csv`), led by epithelial-mesenchymal transition in PCL vs. saline (52 overlapping genes, FDR = 1.59 x 10^-33), glycolysis, and hypoxia. Univariate linear models in `decoupler` gave higher mean PROGENy TGF-beta activity in PCL (5.735 vs. 4.931 in ECM and 3.621 in saline) and higher CollecTRI Myc activity in PCL (8.230 vs. 6.838 in ECM and 6.477 in saline).

### 3. Cross-study severity comparison: label-conditional macrophage overlap, mixed external support, and no replicated fibroblast axis

![Cross-study fibrosis severity comparison in macrophages and fibroblasts](results_v3/figures/figure2_severity_axis.png)

*Figure 2 (`results_v3/figures/figure2_severity_axis.png`). Log2 fold changes for PCL over ECM (GSE175889 sorted cells, 1 week) plotted against mechanically stimulated over standard silicone (GSE227908, 2 weeks) in (A) macrophages (3,674 shared genes; 28 up and 9 down overlapping; genome-wide Spearman rho = 0.1247) and (B) fibroblasts (5,375 shared genes; 3 up and 3 down overlapping; genome-wide Spearman rho = -0.113). Macrophage sorted-set results are label-conditional (only 2 of 37 genes remain when sorted-set labels are rotated); fibroblast results are exploratory.*

Under the deposited GSE175889 sorted-macrophage labels, aligning PCL over ECM (1 week, muscle injury) with mechanically stimulated over standard silicone (GSE227908, 2 weeks, subcutaneous) across 3,674 shared macrophage genes produced a **label-conditional 37-gene macrophage candidate list** (28 upregulated and 9 downregulated; genome-wide Spearman rho = 0.1247; `results_v3/robustness/cross_study_pair_stats.csv`). **Crucially, only 2 of these 37 genes (`Cxcl3`, `Prdx1`) remain when the sorted-set labels are rotated** (`manuscript/supplementary_tables/Table_S6_label_scenario_summary.csv`; see Section 6 below).

Under the deposited labels, the upregulated overlap odds ratio was 14.79 (2x2 table: 28 both, 208 GSE175889-only, 31 GSE227908-only, 3,407 neither; 95% CI 8.74-25.01), exceeding an expression- and detection-matched random gene-set null (1,000 draws: median OR 2.11, 95th percentile 3.57, empirical p = 0.001). Five technical and compositional checks probed this 37-gene candidate list:

- **Equal-cell downsampling (30 repeats, direction-aware):** Retained 28 of 28 upregulated and 9 of 9 downregulated genes in >= 80% of repeats (27 of 28 and 9 of 9 in 100%; `results_v3/robustness/downsampling_overlap_stability.csv`).
- **Doublet removal (Scrublet on full physical libraries):** At 1x the expected 10x loading rate (0.8% per 1,000 cells), Scrublet called 41 of 2,274 cells in sorted ECM, 24 of 1,749 in sorted PCL, 0 of 327 in Saline (indeterminate), 1,531 of 13,835 in 2-week GSE227908 Standard, and 960 of 10,954 in MechStim. All 37 genes kept their direction in both datasets across 0.5x, 1x, and 2x rates; at 1x, 37 of 37 stayed significant in GSE175889 and 36 of 37 in GSE227908 (`Ifitm2` fell just below the fold-change cutoff at log2FC = 0.498; `results_v3/robustness/doublet_removed_per_gene.csv`).
- **Neutrophil contaminant-source sensitivity bound:** Using seven non-severity neutrophil anchor genes (`Retnlg, Ngp, Camp, Ltf, Csf3r, Cxcr2, Mmp8`), estimated contamination fractions were 2.1% (sorted ECM), 2.0% (PCL), 1.6% (Saline), 1.3% (2-week Standard), and 0.9% (MechStim). No gene changed direction at fraction 0.02 in either subtraction mode, and symmetric subtraction never flipped any gene up to 0.20. When contamination was subtracted only from the more fibrotic library, `S100a8` and `S100a9` flipped direction at 0.10 in GSE175889, and in GSE227908 `S100a9` flipped at 0.05, `S100a11` at 0.10, and `Il1b` and `S100a8` at 0.15; at 0.02 under more-fibrotic-only subtraction, 34 of 37 genes remained significant in each dataset (descriptive only; `manuscript/supplementary_tables/Table_S7_contaminant_source_tipping.csv`).
- **Annotation sensitivity:** Dropping `S100a8` and `S100a9` from the neutrophil marker panel moved 77 (Standard) and 101 (MechStim) cells from neutrophil to macrophage in GSE227908 and none in GSE175889; all 37 candidate genes kept their direction and significance (`results_v3/robustness/annotation_sensitivity_per_gene.csv`).
- **Non-circular monocyte-like filtering:** Many of the 28 upregulated genes resemble myeloid recruitment and cell-mix markers (`S100a8, S100a9, Lyz2, Plac8, Ccr2, Ms4a4c, Ifitm2, Ifitm3`), while 6 of the 9 downregulated genes are ribosomal transcripts (`Rpl37, Rpl37a, Rpl38, Rps21, Rps27, Rps29`). Applying an independent classical-monocyte panel containing zero severity genes (`Ly6c2, Sell, F13a1, Vcan, Cd14, Ms4a6c`) across score cutoffs <= 0.0, <= 0.25, and <= 0.50 excluded far more cells in the fibrotic conditions: 84.3%, 63.8%, and 37.0% in PCL vs. 53.3%, 22.5%, and 6.0% in ECM (retaining 16/28, 19/28, and 22/28 up and 6/9, 7/9, and 9/9 down), and 78.8%, 54.9%, and 28.4% in MechStim vs. 64.6%, 37.7%, and 17.3% in Standard silicone (retaining 21/28, 20/28, and 22/28 up and 7/9, 7/9, and 8/9 down; `results_v3/robustness/monocyte_filter_independent_retention.csv`). The candidate overlap therefore blends monocyte-like cell influx with a smaller within-macrophage transcriptional shift.

External checks of the 37 macrophage candidate genes returned mixed agreement and frequent reversals (`Table_S1_macrophage_severity_gene_support.csv`, `Table_S2_severity_gene_support_GSE227908_4wk.csv`):

| External check set | Tested | Same vs. opposite direction | Sig. same vs. opposite (FDR < 0.05, \|log2FC\| >= 0.5) | Sig. same vs. opposite (FDR < 0.05 only) | Notes |
| --- | :---: | :---: | :---: | :---: | --- |
| GSE175889 `CD45_young` | 26 | 11 vs. 15 | 2 vs. 5 | 3 vs. 7 | Same at full cutoffs: `Prdx1, Esd`; FDR-only reversals include `Lyz2, Cd74, Ccr2, H2-Aa, H2-Eb1, Igf1, Rps21` |
| GSE175889 `CD45_old` (also differs in host age) | 28 | 12 vs. 16 | 10 vs. 7 | 10 vs. 9 | FDR-only reversals include `Plac8, Isg15, Ifitm3, Igf1`, and five ribosomal genes |
| GSE227908 4-week macrophages | 36 | 19 vs. 17 | 5 vs. 1 | 12 vs. 16 | Same at full cutoffs: `Slpi, S100a8, S100a9, Ccl9, Igf1`; cell-level FDR flags tiny shifts (e.g. `Il1b` log2FC = -0.006, FDR = 6.5 x 10^-10) |

In **fibroblasts** (5,375 shared genes; exploratory), no reproducible cross-study severity axis emerged. Three upregulated (`Hp, Saa3, Bst2`) and three downregulated genes overlapped between 1-week PCL vs. ECM and 2-week stimulated vs. standard silicone. Although the 3-gene upregulated overlap yielded a Haldane-corrected OR of 12.43 (2x2 table: 3 both, 44 GSE175889-only, 33 GSE227908-only, 5,295 neither; 95% CI 3.98-38.87; matched-null median 4.81, 95th percentile 8.43, empirical p = 0.044), genome-wide correlation was negative (Spearman rho = -0.113). At 4 weeks in GSE227908, **0 of 6** candidate genes agreed significantly while **4 of 6 significantly reversed** (`Saa3`, `Bst2`, `Smpd3` log2FC = +1.87, `Rps28` log2FC = +1.05; `Table_S2_severity_gene_support_GSE227908_4wk.csv`).

### 4. Exploratory longitudinal fibroblast trajectories from 1 to 6 weeks (GSE175889)

![Persistence of fibroblast transcriptional responses from 1 to 6 weeks in GSE175889](results_v3/figures/figure3_fibroblast_persistence.png)

*Figure 3 (`results_v3/figures/figure3_fibroblast_persistence.png`). (A) Longitudinal classification of 1-week and 6-week sorted fibroblast DE genes tested separately against time-matched saline controls; hatched segments denote genes significant at one time point that fell below the 10% detection filter at the other. (B) 1-week vs. 6-week log2 fold changes for PCL vs. saline with persistent genes labeled. All fibroblast analyses rest on one sequencing library per condition and are exploratory.*

In exploratory single-library sorted fibroblasts (`results_v3/fibroblast_1wk_vs_6wk.csv`), most 1-week differential expression signals no longer met thresholds at 6 weeks relative to time-matched 6-week saline controls:

| Contrast | Persistent | No longer significant at 6 wk | Below detection at 6 wk | Late (6 wk only) | Below detection at 1 wk | Reversed |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| **PCL vs. saline** | 112 | 357 | 50 | 83 | 7 | 9 |
| **ECM vs. saline** | 39 | 238 | 36 | 69 | 7 | 7 |
| **ECM vs. PCL** | 38 | 76 | 7 | 67 | 5 | 2 |

Direction-aware equal-cell downsampling (30 repeats, sharing one target cell count per contrast across 1 and 6 weeks) showed that these persistent counts were stable across group sizes: PCL vs. saline at n = 1,441/group (6-week median 212 DE genes, IQR 208-219) retained 94 of 112 persistent genes (82 in 100% of repeats) in >= 80% of repeats; ECM vs. saline at n = 1,728/group (6-week median 123 DE genes, IQR 122-126) retained 36 of 39 persistent genes (33 in 100% of repeats) in >= 80% of repeats (median retention rate 1.0 in both).

PCL retained nearly three-fold more persistent genes than ECM (112 vs. 39). Persistent PCL genes combined matrix-remodeling transcripts (`Cthrc1, Postn, Col1a1, Col1a2, Col3a1, Col5a1, Col5a2, Fn1, Bgn, Sparc, Timp1, Mmp14`) with chemokines and acute-phase genes (`Saa3, Hp, Ccl2, Ccl7, Ccl8, Cxcl1, Cxcl12`), alongside persistent suppression of homeostatic matrix regulators (`Gsn, Myoc, Fmod, Smoc2, Ltbp4, Dcn, Ogn`). Because GSE175889 has one sequencing library per condition and no 6-week macrophage data, these trajectories serve as a hypothesis for multi-animal validation rather than confirmed in vivo biology.

### 5. Within-study macrophage library discordance and pseudobulk audit (GSE175889)

![Pairwise fold-change correlations and condition-label permutation audit across GSE175889 macrophage library sets](results_v3/figures/figure_s1_library_discordance.png)

*Figure S1, Figure 4 in the manuscript (`results_v3/figures/figure_s1_library_discordance.png`). (A) Pairwise Spearman correlation of macrophage log2 fold changes between GSE175889 library sets for each contrast. (B) All six condition-label permutations between the 2019 10x Chromium sorted macrophage set and each 2021 Drop-seq CD45-enriched set, ranked by mean Spearman rho of within-set centered log-CPM profiles (deposited identity mapping shaded).*

Across the three GSE175889 macrophage library sets (`Macrophage_sorted`, `CD45_young`, `CD45_old`, each with its own saline library), requiring a gene to be significant in the same direction in both PCL vs. saline and ECM vs. saline in >= 2 of 3 sets yielded 40 upregulated and 79 downregulated genes (119 total), but **0 upregulated and 0 downregulated genes** agreed across all 3 sets (`manuscript/supplementary_tables/Table_S3_implant_vs_saline_macrophage.csv`, 6,071 tested genes).

Per-set fold changes explain the breakdown (`results_v3/robustness/macrophage_library_pair_rho.csv`). The >= 2-of-3 hits came almost entirely from `CD45_young` and `CD45_old` agreeing in the opposite direction from `Macrophage_sorted`: remodeling and glycolytic transcripts (`Spp1, Arg1, Mmp12, Ctsl, Cxcl3, Fn1, Ctsk, Pkm, Eno1, Ldha, Gapdh, Cd36`) were downregulated in both CD45-enriched sets yet upregulated in sorted macrophages, while `Egr1, Jun, Nfkbiz, Btg2`, and `Fcrls` moved in the opposite direction. Fold changes in both CD45-enriched sets correlated negatively with `Macrophage_sorted` for PCL vs. saline (Spearman rho = -0.584 in young, -0.597 in old) and ECM vs. saline (rho = -0.343 in young, -0.227 in old), whereas `CD45_young` and `CD45_old` correlated positively with each other (PCL vs. saline rho = 0.450, ECM vs. saline rho = 0.660, ECM vs. PCL rho = 0.243).

Pooling the three GSE175889 macrophage library sets (9 pseudobulk samples, 10,821 genes) in `PyDESeq2` (`~ library_set + condition`; `results_v3/robustness/pseudobulk_macrophage_GSE175889.csv`) produced only 1 significant gene for PCL vs. saline (`Mmp9`), 1 for ECM vs. PCL (`F11r`), and 47 for ECM vs. saline (FDR < 0.05). Among the 37 candidate macrophage severity genes, 36 of 37 had an identical pseudobulk adjusted p-value of 0.9999 and the 37th was 0.731. Because the 31/37 same-direction pseudobulk count includes the sorted library from which those genes were selected and pools discordant library sets, pseudobulk is not treated as evidence of support.

### 6. Sensitivity to condition-label scenarios (GSE175889)

![Sensitivity of cross-study overlap, within-study agreement, and pseudobulk results across three GSE175889 label scenarios](results_v3/figures/figure_s2_label_scenarios.png)

*Figure S2, Figure 5 in the manuscript (`results_v3/figures/figure_s2_label_scenarios.png`). Cross-study severity overlap, within-study GSE175889 agreement, and library-level pseudobulk DE counts across the three GSE175889 label scenarios (`manuscript/supplementary_tables/Table_S6_label_scenario_summary.csv`).*

Rerunning every label-dependent analysis under three label scenarios quantifies how strongly the macrophage results depend on the deposited `Macrophage_sorted` labels (`results_v3/robustness/label_scenario_summary.csv`, `Table_S6_label_scenario_summary.csv`):

| Label scenario | Label mapping changed | Macrophage severity overlap with GSE227908 (2 wk) | Implant vs. saline >= 2/3 sets | Pseudobulk DE (FDR < 0.05): PCL vs. Sal / ECM vs. Sal / ECM vs. PCL |
| --- | --- | --- | :---: | :---: |
| **As deposited (primary)** | None | 37 genes (28 up, 9 down); up OR 14.79 (95% CI 8.74-25.01, emp. p = 0.001); rho = 0.1247 (3,674 shared genes) | 119 (0 in 3/3) | 1 / 47 / 1 |
| **CD45 sets rotated** | In `CD45_young` and `CD45_old`: PCL->ECM, Saline->PCL, ECM->Saline | 37 genes (unchanged by construction; uses `Macrophage_sorted` only) | 98 | 450 / 57 / 213 |
| **Sorted set rotated** | In `Macrophage_sorted`: ECM->PCL, PCL->Saline, Saline->ECM | **Only 2 of 37 original genes remain (`Cxcl3, Prdx1`).** New overlap: 10 up (`Saa3, Mmp12, Eno1, Cxcl3, Gapdh, Tmsb10, Rpl35, Prdx1, Ftl1, Wfdc17`), 2 down (`Igfbp4, Tsc22d3`); up OR 7.04 (95% CI 3.50-14.14, emp. p = 0.011); down OR 1.25 (95% CI 0.34-4.57, emp. p = 0.90); rho = -0.0384 (3,655 shared genes) | 154 | 213 / 446 / 57 |

Higher pseudobulk DE counts under either rotated scenario are expected because both rotations were defined to align the two platforms, so they do not serve as evidence that a rotation is correct. In addition, the sorted-rotated scenario would require a labeling difference already present in the original 2019 deposit ([GSE138027](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138027)).

## The GSE175889 sample-identity question

### What was observed

Within [GSE175889](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175889), the 1-week sorted macrophage libraries (`Macrophage_sorted`: `GSM5350814` ECM, `GSM5350815` PCL, `GSM5350816` Saline; 10x Chromium, 16-nt barcodes) originate from a separate 2019 experiment ([GSE138027](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138027), [Sommerfeld et al. 2019](https://doi.org/10.1126/sciimmunol.aax4783)), whereas the CD45-enriched young (`CD45_young`: `GSM5350802-804`) and old (`CD45_old`: `GSM5350798-800`) libraries and the fibroblast libraries are 2021 Drop-seq-type libraries (12-nt barcodes) from [Cherry et al. (2021)](https://doi.org/10.1038/s41551-021-00770-5). Condition and platform/cohort are therefore partly confounded, and `CD45_young` vs. `CD45_old` also differ in host age.

Under deposited labels, macrophage fold changes anti-correlated between `Macrophage_sorted` and both CD45-enriched sets. Evaluating all 6 condition-label permutations on within-set centered log-CPM profiles (top 1,000 variable genes; `results_v3/robustness/gse175889_label_permutation_audit.csv`) ranked the deposited identity mapping **5th of 6** in `CD45_old` (mean rho = -0.108) and **6th of 6** in `CD45_young` (mean rho = -0.191). The cyclic rotation `ECM->PCL, PCL->Saline, Saline->ECM` ranked 1st in both sets, though with modest mean rho (0.213 in old, 0.296 in young). By contrast, running the same six-permutation diagnostic on 1-week vs. 6-week sorted fibroblasts ranked the deposited identity mapping **1st of 6** (mean rho = 0.447; `results_v3/robustness/fibroblast_label_permutation_audit.csv`).

Evaluating all 6 macrophage permutations directly on contrast-level log2 fold-change vectors produced the same top-ranked cyclic rotation (`results_v3/robustness/gse175889_contrast_rotation_audit.csv`):

| Target set | Mapping (`Sorted -> Target`) | Identity? | rho (PCL vs. Saline) | rho (ECM vs. Saline) | rho (ECM vs. PCL) | Mean contrast rho |
| --- | --- | :---: | :---: | :---: | :---: | :---: |
| Old CD45-enriched | `ECM->PCL, PCL->Saline, Saline->ECM` | No | `+0.4717` | `+0.1356` | `+0.4057` | `+0.3377` |
| Old CD45-enriched | `ECM->ECM, PCL->PCL, Saline->Saline` | **Yes** | `-0.5970` | `-0.2270` | `+0.0226` | `-0.2671` |
| Young CD45-enriched | `ECM->PCL, PCL->Saline, Saline->ECM` | No | `+0.5569` | `+0.2825` | `+0.3264` | `+0.3886` |
| Young CD45-enriched | `ECM->ECM, PCL->PCL, Saline->Saline` | **Yes** | `-0.5837` | `-0.3428` | `-0.1069` | `-0.3445` |

Library-level composition and marker levels tracked the same pattern. In both CD45-enriched sets, the library labeled ECM had the fewest macrophages (84 in young, 104 in old) and 1 neutrophil, while the library labeled Saline had 762 (young) and 1,591 (old) macrophages, 173 and 150 neutrophils, and the highest `Spp1`, `Arg1`, and `S100a8/9` expression with the lowest `Retnla`. In `Macrophage_sorted`, Saline had the fewest macrophages (318), while PCL had the highest `Spp1`, `S100a8/9`, and neutrophils (42 vs. 0) and the lowest `Retnla`.

### What was checked

To trace the discordance as far as public records allow without assuming which labels are right, a four-part provenance audit (`scripts/run_provenance.py`, `docs/adr/0012`, `manuscript/supplementary_tables/Table_S8_provenance_audit.csv`) checked four public sources:

1. **Direct deposit comparison (`GSE138027` vs. `GSE175889` `Macrophage_sorted`):** Aligning raw count matrices by cell barcode showed that every `Macrophage_sorted` library matched its own condition in `GSE138027` cell for cell and no other (`ECM` to `ECM`, `Synthetic` to `PCL`, `PBS` to `Saline`): ECM (2,280 cells; 4,218,490 nonzero entries; 14,586,276 total UMI), PCL (1,753 cells; 3,460,912 nonzero entries; 11,006,118 total UMI), and Saline (341 cells; 581,237 nonzero entries; 1,888,343 total UMI), totaling 4,374 cells and 13,242 genes with zero mismatched entries.
2. **Cell-count reconciliation against Cherry et al. (2021) Supplementary Tables 2 and 5 and GEO age metadata:** Across all eight CD45-enriched libraries (young and old; ECM, PCL, Saline, and Naive), pre-QC GEO counts and pipeline post-QC counts were compared with the published supplementary tables:

| Library | GEO Pre-QC | Our Post-QC | Cherry Table 2 | Cherry Table 5 |
| --- | :---: | :---: | :---: | :---: |
| Old ECM | 1,049 | 974 | 768 | 977 |
| Old PCL | 2,514 | 2,372 | 2,423 | 2,411 |
| Old Saline | 3,738 | 3,307 | 1,900 | 3,607 |
| Old Naive | 4,272 | 4,131 | 4,202 | 4,165 |
| Young ECM | 904 | 745 | 977 | 768 |
| Young PCL | 2,553 | 2,390 | 2,411 | 2,423 |
| Young Saline | 2,047 | 1,737 | 3,607 | 1,909 |
| Young Naive | 4,409 | 4,165 | 4,165 | 4,201 |

Table 2 matches Table 5 with the young and old labels exchanged in most entries: Table 2's young counts equal Table 5's old counts in all four conditions (977, 2,411, 3,607, and 4,165), while its old counts equal Table 5's young counts for ECM (768) and PCL (2,423) and differ slightly for Saline (1,900 vs. 1,909) and Naive (4,202 vs. 4,201). In Table 2, young ECM (977 vs. 904) and young Saline (3,607 vs. 2,047) exceed the raw cell counts deposited on GEO, which QC filtering cannot produce. That points to Table 2 rather than the GEO deposit (whose age metadata agree with the deposited matrices) as the likely site of the age-label exchange. Because Table 5 contains no cell barcodes, a barcode-level join was not possible.

3. **Prespecified naive-anchor audit:** Using the naive CD45-enriched libraries (`GSM5350801` old CD45, `GSM5350805` young CD45), the audit fixed the prior expectation that Saline should rank closest to Naive on macrophage pseudobulk profiles, and prespecified that deposited labels remain primary regardless of outcome. `CD45_old` matched that expectation (Saline closest to Naive), whereas `CD45_young` did not (PCL ranked closest, then Saline, then ECM). Diagnostic fibroblast checks were likewise split (`Fibroblast_6wk` ranked Saline closest; `Fibroblast_sorted` ranked ECM closest).
4. **24-way permutation diagnostics:** Scoring all 4! = 24 macrophage pseudobulk mappings of `Macrophage_sorted` plus naive into each CD45-enriched set ranked `ECM->Naive, PCL->Saline, Saline->PCL` first in both sets (Spearman rho = 0.463 old, 0.341 young), while the deposited mapping ranked 19th (old) and 22nd (young) of 24. Comparing `CD45_young` directly against `CD45_old` ranked exchanging ECM and PCL first (rho = 0.219), with the identity mapping 9th of 24.

### What it does and does not show

- **What it shows:** The sorted macrophage condition labels in GSE175889 were carried over unchanged from the 2019 deposit (`GSE138027`), the young/old cell-count exchange most likely sits in Cherry et al. Table 2 rather than the GEO deposit, and macrophage fold changes in `Macrophage_sorted` and the two CD45-enriched sets do not agree under deposited labels.
- **What it does not show:** This discordance is an unresolved empirical observation, not proof of a labeling error in any library, and does not assign fault. Because `Macrophage_sorted` (2019 10x Chromium) and the CD45-enriched sets (2021 Drop-seq) differ jointly in cohort and platform, within-set centering cannot remove effects that vary across both condition and platform/cohort. Even top-ranked permutations achieve only modest correlations, and external-study agreement with GSE227908 is never used to choose a labeling because doing so would be circular. Public records alone cannot verify the original physical sample identities, so deposited labels remain the primary analysis and rotated scenarios are reported alongside them.

## Datasets

This project exclusively reanalyzes publicly available, previously published data and involved no new animal experiments. [GSE233843](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233843) (heterotopic ossification pharmacologic perturbation) was screened and excluded because it lacks a biomaterial implant comparison.

| GEO series | Source study | Murine model and site | Platform and barcode length | Conditions analyzed | Analytical role |
| --- | --- | --- | --- | --- | --- |
| [GSE175889](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175889) | [Cherry et al., *Nat Biomed Eng* 2021](https://doi.org/10.1038/s41551-021-00770-5); sorted macrophages from [Sommerfeld et al., *Sci Immunol* 2019](https://doi.org/10.1126/sciimmunol.aax4783) | C57BL/6 volumetric muscle loss (quadriceps); sorted fibroblasts, sorted macrophages, and CD45-enriched immune fractions | Drop-seq, 12-nt barcodes (fibroblasts, CD45-enriched young/old); 10x Chromium, 16-nt barcodes (sorted macrophages) | Saline, PCL, ECM (1 wk); sorted fibroblasts also at 6 wk; naive CD45-enriched (`GSM5350801`, `GSM5350805`) and naive fibroblast libraries (`GSM5350809`, `GSM5350813`) for provenance audit | Within-study implant-vs-saline audit across 3 macrophage sets; ECM vs. PCL; 1 wk vs. 6 wk fibroblast persistence; cross-study severity comparison (1 wk); provenance audit against `GSE138027` |
| [GSE138027](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138027) | [Sommerfeld et al., *Sci Immunol* 2019](https://doi.org/10.1126/sciimmunol.aax4783) | C57BL/6 volumetric muscle loss (quadriceps); sorted macrophages | 10x Chromium, 16-nt barcodes | ECM, Synthetic, PBS (1 wk) | Provenance audit cell-for-cell barcode comparison against GSE175889 `Macrophage_sorted` |
| [GSE203099](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203099) | [Kim et al., *J Invest Dermatol* 2022](https://doi.org/10.1016/j.jid.2022.06.014) | Murine sponge and silk implants placed intra-abdominally onto the peritoneal wall (per [Liang et al. 2024](https://doi.org/10.3390/biology13070540); GEO lists `'Foreign body granuloma, Sponge_2 wks'`) | 10x Chromium | Control (`GSM6153772`, GEO lists `'Thioglycollate-elicited macrophages'`), Sponge (2 wk), Silk (2 wk) | External lineage-annotation validation against author `Initial_clustering` labels and control-composition audit (no DE contrasts; not placed on the severity axis because neither Kim et al. nor Liang et al. ranks sponge vs. silk by fibrosis severity) |
| [GSE227908](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227908) | [Padmanabhan et al., *Nat Biomed Eng* 2023](https://doi.org/10.1038/s41551-023-01091-5) | Murine silicone implant capsule +/- mechanical stimulation (4 sequencing libraries built from tissue of 20 mice) | 10x Chromium | 2 wk: Standard (`GSM7110608_C`), MechStim (`GSM7110610_M`); 4 wk: Standard (`GSM7110609_J3`), MechStim (`GSM7110611_LM8`) | Cross-study severity comparison (2 wk) and additional 4-wk time-point retention and reversal check (4-wk pair is never used to construct the severity axis) |

Note on GSE203099: the primary Methods text of [Kim et al. (2022)](https://doi.org/10.1016/j.jid.2022.06.014) could not be accessed directly; anatomical-site details follow [Liang et al. (2024)](https://doi.org/10.3390/biology13070540) Section 3.1, and `GSM6153772` is loaded only to validate author labels and quantify cell-type composition.

## Methods in detail

All thresholds, marker panels, program gene lists, and random seeds (`random_state = 0`) are defined in `config.yaml`. Every dataset is processed independently in Python 3.11 using `scanpy` ([Wolf et al. 2018](https://doi.org/10.1186/s13059-017-1382-0)).

### Quality control and clustering

- Remove cells with `< 200` detected genes or `> 20%` mitochondrial UMI fraction (`mt-` prefix).
- Remove genes detected in `< 10` cells.
- Store raw counts in `adata.layers["counts"]`.
- Normalize remaining counts to 10^4 counts per cell (CP10K) and transform with `log(1 + x)` (`log1p(CP10K)`).
- Run PCA (30 principal components on 2,000 Seurat-flavor highly variable genes), build a 15-nearest-neighbor graph, and cluster with Leiden at resolution 1.0 ([Traag et al. 2019](https://doi.org/10.1038/s41598-019-41695-z)).

### Lineage annotation, program scoring, and pathway/TF activity

Each Leiden cluster is assigned to its highest-scoring canonical mouse marker panel using `scanpy.tl.score_genes` (clusters with maximum mean score `<= 0` are labeled `Unassigned`):

- **Macrophages:** `Adgre1, Cd68, Csf1r, C1qa, C1qb, Mrc1, Fcgr1, Ms4a7, Apoe`
- **Monocytes** (annotated separately and excluded from primary macrophage DE): `Ly6c2, Ccr2, Plac8, Sell, F13a1`. `Chil3` and `Hp` are omitted because `Chil3` is induced in Type 2 ECM macrophages ([Sadtler et al. 2016](https://doi.org/10.1126/science.aad9272); [Sommerfeld et al. 2019](https://doi.org/10.1126/sciimmunol.aax4783)) and `Hp` is a broad acute-phase transcript expressed across myeloid and stromal cells. Because `Plac8` and `Ccr2` also appear in the candidate severity overlap, both are excluded from the independent monocyte sensitivity filter below.
- **Fibroblasts:** `Col1a1, Col1a2, Col3a1, Pdgfra, Dcn, Lum`
- **Mural:** `Rgs5, Kcnj8, Notch3, Myh11` (scored alongside the other panels so mural clusters receive the `Mural` label instead of `Fibroblast`)

Macrophage transcriptional programs plotted in Figure 1A (`config.yaml`, `scanpy.tl.score_genes`):

- **Type 2:** `Mrc1, Retnla, Arg1, Mgl2, Clec10a, Cd163, Il4ra, Chil3`
- **Type 17 / IL-1:** `Il1b, Il6, Il23a, Cxcl1, Cxcl2, Cxcl5, Lcn2, Nos2, Ptgs2`
- **Phagocytic:** `Mertk, Axl, Cd36, Trem2, Marco, Msr1, Gas6, Lgals3, Cd68`
- **Monocyte-like:** `Ly6c2, Ccr2, Plac8, S100a8, S100a9`

External lineage concordance is measured in GSE203099 by cross-tabulating pipeline cluster labels against the authors' `Initial_clustering` labels, and library-level cell-type proportions are recorded in `results_v3/cell_proportions_by_condition.csv`.

Pathway enrichment uses human MSigDB Hallmark gene sets ([Liberzon et al. 2015](https://doi.org/10.1016/j.cels.2015.12.004)) translated to mouse via a pinned HGNC Comparison of Orthology Predictions (HCOP) table (`min_evidence >= 3`, 1:1 orthologs only; 6,913 of 7,322 entries mapped, 94.4%; `results_v3/hallmark_mouse_coverage.csv`, `docs/adr/0006`, `docs/adr/0007`), tested with one-sided Fisher's exact test and Benjamini-Hochberg FDR control across 600 contrast-direction-pathway tests. Pathway (PROGENy TGF-beta) and transcription factor (CollecTRI Myc) activities in 1-week sorted fibroblasts are inferred with `decoupler` univariate linear models ([Badia-i-Mompel et al. 2022](https://doi.org/10.1093/bioadv/vbac016)) when `--with-decoupler` is passed.

### Differential expression

Within each dataset and cell type, pairwise contrasts require `>= 20` cells per condition. Genes detected in `>= 10%` of cells in either condition are tested with a two-sided Wilcoxon rank-sum test with tie correction on `log1p(CP10K)` expression and Benjamini-Hochberg FDR control. Fold changes are computed on linear CP10K means as `log2((mu_group + 1) / (mu_ref + 1))`. Genes are called differentially expressed at `FDR < 0.05` and `|log2FC| >= 0.5`; detection-rate differences (`pct_diff`) and absolute effect-size ranks (`rank_abs_log2FC`) are stored alongside p-values. Because every cohort provides one sequencing library per condition, cell-level Wilcoxon p-values reflect within-library cellular variance rather than variance across independent animals ([Squair et al. 2021](https://doi.org/10.1038/s41467-021-25960-2); [Zimmerman et al. 2021](https://doi.org/10.1038/s41467-021-21038-1)) and are used strictly for within-study ranking.

### Library-level pseudobulk

Raw macrophage counts in GSE175889 are summed per `(library_set, condition)` sample across `Macrophage_sorted`, `CD45_young`, and `CD45_old` (9 pseudobulk samples across three distinct library sets rather than independent biological specimens; 10,821 genes) and modeled with `PyDESeq2` ([Muzellec et al. 2023](https://doi.org/10.1093/bioinformatics/btad547)) using the design `~ library_set + condition` (`docs/adr/0003`).

### Cross-study severity comparison, matched null, and longitudinal trajectories

- **Within-study implant-vs-saline macrophage agreement (GSE175889):** A gene is counted only if significant in the same direction in both PCL vs. saline and ECM vs. saline in `>= 2` of the 3 macrophage library sets (`Macrophage_sorted`, `CD45_young`, `CD45_old`, each paired with its own saline library); the 3-of-3 count is reported alongside.
- **Cross-study severity comparison:** Aligns PCL over ECM (GSE175889, 1 week, muscle injury) with mechanically stimulated over standard silicone (GSE227908, 2 weeks, subcutaneous) so positive `log2FC` denotes the more fibrotic condition.
- **Overlap statistics and expression-/detection-matched null:** Reports full 2x2 overlap tables, odds ratios with the Haldane-Anscombe correction (`+0.5` added to all four cells), Woolf 95% confidence intervals, and a stratified permutation null (1,000 draws matching gene counts within deciles of mean cross-study detection rate).
- **Symmetric external checks:** External support and reversals for candidate overlap genes are quantified in `CD45_young`, `CD45_old`, and the 4-week GSE227908 pair across four outcomes: same direction of `log2FC`, opposite direction of `log2FC`, significant in the same direction, and significant in the opposite direction (evaluated both at `FDR < 0.05` with `|log2FC| >= 0.5` and at `FDR < 0.05` without an FC cutoff).
- **Longitudinal fibroblast trajectories (GSE175889, 1 wk vs. 6 wk):** Each time point is tested independently against its time-matched saline control and sorted into six classes: *Persistent* (significant both time points, same sign), *No longer significant at 6 weeks* (significant at 1 wk, tested but not significant at 6 wk), *Below detection at 6 weeks* (significant at 1 wk, `< 10%` detection at 6 wk), *Late* (significant at 6 wk, tested but not significant at 1 wk), *Below detection at 1 week* (significant at 6 wk, `< 10%` detection at 1 wk), and *Reversed* (significant both time points, opposite signs).

### Seven sensitivity checks

1. **Non-circular monocyte-like filtering:** Because four of the five genes in the original monocyte-like program (`Ccr2, Plac8, S100a8, S100a9`) overlap the 28 upregulated candidate severity genes, an independent classical-monocyte panel with zero severity genes (`Ly6c2, Sell, F13a1, Vcan, Cd14, Ms4a6c`) is swept across score cutoffs `<= 0.0`, `<= 0.25`, and `<= 0.50` in GSE175889 sorted macrophages and 2-week GSE227908 macrophages.
2. **Doublet sensitivity:** Scrublet is run on each full physical library before cell-type subsetting, calling top-scoring cells at 0.5x, 1x, and 2x the expected 10x loading rate (0.8% per 1,000 cells) and removing them before rerunning macrophage DE. Any library whose observed scores fail to separate from simulated doublets is reported as indeterminate with no cells removed.
3. **Contaminant-source sensitivity bound (`docs/adr/0011`):** Because GEO deposits filtered cell-only matrices without empty droplets for GSE175889 and GSE227908, empty-droplet models (SoupX, CellBender) cannot be fit. Instead, a neutrophil expression profile is taken from each library's own neutrophils when `>= 20` neutrophils are present, or from the study's pooled neutrophils otherwise. Seven non-severity neutrophil anchor genes (`Retnlg, Ngp, Camp, Ltf, Csf3r, Cxcr2, Mmp8`) estimate each library's plausible contamination fraction. The profile is subtracted at fractions `0, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20` either from both libraries in a contrast (symmetric) or only from the more fibrotic library. A gene's tipping fraction is the smallest fraction at which it loses its expected direction (`Table_S7_contaminant_source_tipping.csv`). This is a directional stability bound, not an ambient-RNA correction; post-subtraction significance is descriptive only.
4. **Annotation sensitivity:** Clusters are re-annotated after dropping `S100a8` and `S100a9` from the neutrophil marker panel (retaining `Retnlg, Csf3r, Cxcr2, Ngp, Camp, Ltf`) to check whether neutrophil-macrophage boundary shifts alter the candidate overlap.
5. **Equal-cell downsampling:** DE is repeated 30 times after randomly downsampling both conditions to equal cell counts for 1-week and 6-week fibroblasts and 1-week/2-week macrophages. Retention is direction-aware (significant in the same direction). For fibroblasts, the 1-week and 6-week comparisons of a contrast share one target cell count (`n = 1,441`/group for PCL vs. saline; `n = 1,728`/group for ECM vs. saline).
6. **Non-cycling fibroblast subset:** 1-week fibroblast DE is repeated after restricting to cells scoring `<= 0` on a cell-cycle panel (`Mki67, Top2a, Ccnb1, Pcna, Mcm6, Ube2c`).
7. **Expression- and detection-matched overlap null:** 1,000 stratified permutation draws matching gene counts within deciles of mean cross-study detection rate, paired with full 2x2 counts, Haldane-Anscombe odds ratios, and Woolf 95% CIs.

### Label-permutation audits and label scenarios

All 3! = 6 condition-label permutations between `Macrophage_sorted` and each CD45-enriched library set are scored both on within-set centered log-CPM profiles (top 1,000 variable genes) and directly on contrast-level `log2FC` vectors (`PCL_vs_Saline`, `ECM_vs_Saline`, `ECM_vs_PCL`). The same six-permutation audit is run on 1-week vs. 6-week sorted fibroblasts as a diagnostic. Every label-dependent analysis is run under three label scenarios (`docs/adr/0010`, `Table_S6_label_scenario_summary.csv`): `as_deposited` (primary), CD45 sets rotated (deposited PCL read as ECM, Saline as PCL, ECM as Saline), and sorted set rotated (deposited ECM read as PCL, PCL as Saline, Saline as ECM, recomputing the severity comparison against GSE227908). Agreement with GSE227908 is reported per scenario and never used to pick one.

### Provenance audit

`scripts/run_provenance.py` (`docs/adr/0012`) runs four independent checks summarized in `Table_S8_provenance_audit.csv`: (1) barcode-aligned entry-by-entry count comparison of `GSE138027` against GSE175889 `Macrophage_sorted`; (2) comparison of GEO pre-QC and pipeline post-QC counts against Cherry et al. Supplementary Tables 2 and 5 and GEO SOFT age metadata across all eight CD45-enriched libraries; (3) a prespecified naive-anchor audit on macrophage pseudobulk profiles using `GSM5350801` and `GSM5350805` (plus fibroblast diagnostic checks); and (4) diagnostic 24-way (`4!`) macrophage pseudobulk permutation rankings (`Macrophage_sorted` + naive into `CD45_old` and `CD45_young`, and `CD45_young` vs. `CD45_old`). The provenance script annotates label scenarios only; nothing in `run_all.py`'s outputs depends on it.

## How to interpret and reuse the gene lists

### What is supported (within stated scope)

- **Control exclusion in GSE203099:** `GSM6153772` lacks stromal cells (4 fibroblasts vs. 942-2,424 in implants) and should be excluded from tissue-matched implant-vs-control differential expression.
- **Lineage annotation in GSE203099:** The marker-panel workflow matches author-assigned cell lineages across fibroblasts, neutrophils, endothelial cells, T/NK cells, and B cells and resolves the combined myeloid cluster into macrophages, monocytes, and dendritic cells.
- **Within-study GSE175889 macrophage discordance:** Pooling or combining the three GSE175889 macrophage library sets does not yield a shared implant-vs-saline signature (0 genes agree across all 3 sets; fold changes anti-correlate between sorted 10x and CD45-enriched Drop-seq libraries).
- **Label-conditional 37-gene macrophage candidate list:** Under deposited `Macrophage_sorted` labels, these 37 genes overlap in direction between 1-week PCL vs. ECM and 2-week stimulated vs. standard silicone above a detection-matched null (OR 14.79 vs. null median 2.11) and keep their direction under equal-cell downsampling, Scrublet doublet removal, neutrophil-panel boundary perturbation, and estimated neutrophil contamination (0.9-2.1%). When filtering or prioritizing from `Table_S1_macrophage_severity_gene_support.csv` and `Table_S2_severity_gene_support_GSE227908_4wk.csv`, inspect each gene's `label_scenario` stability (`Table_S6_label_scenario_summary.csv`), monocyte-filter retention (`results_v3/robustness/monocyte_filter_independent_retention.csv`), neutrophil tipping fraction (`Table_S7_contaminant_source_tipping.csv`), and external reversal flags.

### What is exploratory

- **All fibroblast outputs** (1-week PCL vs. ECM vs. saline DE, Hallmark enrichment, PROGENy TGF-beta and CollecTRI Myc activities, and 1-to-6-week persistence classifications): every fibroblast comparison rests on one sequencing library per condition with no library-level test and no 6-week macrophage counterpart.
- **Persistent PCL fibroblast candidates:** The 112 persistent PCL genes (vs. 39 in ECM), pairing matrix-remodeling genes (`Cthrc1, Postn, Col1a1, Timp1`) with chemokines and acute-phase transcripts (`Ccl2, Cxcl1, Saa3`) and sustained suppression of homeostatic matrix regulators (`Dcn, Fmod, Ltbp4`), represent a candidate hypothesis for multi-animal validation rather than established chronic biology.

### What not to conclude

- **Do not treat the 37-gene macrophage list as a universal or label-independent fibrosis signature:** Only 2 of 37 genes (`Cxcl3, Prdx1`) survive when sorted-set labels are rotated; monocyte-like cell influx drives much of the signal; 6 of 9 downregulated genes are ribosomal; and external checks (`CD45_young`, `CD45_old`, 4-week GSE227908) show frequent significant reversals alongside agreement.
- **Do not treat `S100a8` and `S100a9` as immune to neutrophil contamination:** Although estimated contamination (0.9-2.1%) does not flip any gene, `S100a8` and `S100a9` are the candidate genes most exposed if contamination affects only the more fibrotic library (flipping at fractions 0.05-0.15).
- **Do not treat cell-level Wilcoxon FDR values as biological replicate p-values:** Single-library designs inflate cell-level significance (for example, `Il1b` at 4 weeks in GSE227908 has log2FC = -0.006 with FDR = 6.5 x 10^-10).
- **Do not treat pseudobulk direction counts or rotated pseudobulk hit counts as confirmation:** The 31/37 same-direction pseudobulk count includes the sorted library used for selection and pools discordant sets, and higher pseudobulk DE counts after rotation are expected by construction because the rotation aligns the library sets.
- **Do not claim a shared fibroblast severity axis:** Cross-study fibroblast correlation is negative (rho = -0.113) and 4 of 6 candidate genes significantly reverse at 4 weeks.
- **Do not infer physical sample swaps or fault from the permutation audits alone:** Condition and platform/cohort remain partly confounded in GSE175889.

## Repository layout

```text
fbr-meta/
├── .github/
│   └── workflows/                     # CI running ruff and pytest (including the smoke test)
├── config.yaml                        # All QC thresholds, marker panels, gene lists, and seeds
├── data/
│   └── SHA256SUMS                     # SHA-256 checksums for all public input files (raw data untracked)
├── docs/
│   └── adr/                           # 13 architecture decision records
├── GLOSSARY.md                        # Project terminology and definitions
├── src/
│   └── fbr_meta/                      # Python analysis package
├── scripts/
│   ├── checksum_inputs.py             # Check downloaded inputs against data/SHA256SUMS
│   ├── run_all.py                     # Main within-study, cross-study, pseudobulk, and sensitivity pipeline
│   ├── run_provenance.py              # Four-part GSE175889 provenance audit
│   ├── collect_numbers.py             # Build results_v3/numbers_for_manuscript.csv ledger
│   ├── make_figures.py                # Generate figures and legends in results_v3/figures/
│   ├── export_supplementary.py        # Export Supplementary Tables S1-S8 and README
│   └── export_release.py              # Build and verify archival release bundle
├── tests/
│   ├── test_smoke.py                  # End-to-end smoke test on synthetic inputs (marker: smoke)
│   └── smoke_fixtures.py              # Synthetic inputs for the smoke test
├── results_v3/
│   ├── figures/                       # Figures (PNG and PDF) and figure legends
│   ├── meta/                          # External-study DE, annotation checks, and severity comparison
│   ├── provenance/                    # Provenance audit tables and summaries
│   ├── robustness/                    # Pseudobulk, label-scenario, and sensitivity outputs
│   ├── numbers_for_manuscript.csv     # 757-entry manuscript number ledger
│   ├── run_info.json                  # Run metadata, versions, commit, self-checks, and hashes
│   └── run_manifest.json              # Files written by the run with SHA-256 hashes
├── manuscript/
│   └── supplementary_tables/          # Supplementary Tables S1-S8 (CSV) and README
├── environment.yml                    # Direct dependencies with version ranges
├── environment.lock.yml               # Exact pinned osx-arm64 environment that produced results_v3/
├── CITATION.cff                       # Citation metadata
└── LICENSE                            # MIT License
```

## Install

```bash
conda env create -f environment.yml
conda activate fbr-arm
```

`environment.yml` lists the direct dependencies with version ranges. `environment.lock.yml` is the exact environment that produced `results_v3/` (`osx-arm64`, exported with `conda env export --no-builds`; its `pip:` section pins the pip-installed packages, including `pydeseq2` and `decoupler`). To reproduce the published outputs on the same platform, create the environment from the lock file instead:

```bash
conda env create -f environment.lock.yml
```

## Data download

Download the public input files into `data/` (none of the raw data are tracked in git):

| Path | Source |
| --- | --- |
| `data/GSE175889_RAW/` | `GSE175889_RAW.tar` from the [GSE175889](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175889) page, extracted (the pipeline also accepts the `.tar` itself) |
| `data/GSE203099_raw_counts.txt.gz`, `data/GSE203099_meta_data.txt.gz` | Supplementary files on the [GSE203099](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203099) page |
| `data/GSE227908_RAW.tar` | Supplementary file on the [GSE227908](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227908) page |
| `data/gene_sets/h.all.v7.0.symbols.gmt` | MSigDB Hallmark collection, human symbols ([MSigDB](https://www.gsea-msigdb.org/gsea/msigdb), free registration) |
| `data/gene_sets/human_mouse_hcop_fifteen_column.txt.gz` | HCOP human-mouse orthology table from `https://storage.googleapis.com/public-download-files/hcop/`; translates the Hallmark sets to mouse and is used by `--with-decoupler` (see `docs/adr/0006`, `docs/adr/0007`) |

Provenance audit inputs (`scripts/run_provenance.py`, `docs/adr/0012`), all public:

| Path in `data/` | Source |
| --- | --- |
| `data/GSE175889_RAW/GSM5350801_*`, `GSM5350805_*`, `GSM5350809_*`, `GSM5350813_*` | The four Naive libraries, part of `GSE175889_RAW.tar` |
| `data/provenance/GSE138027/GSE138027_counts.csv.gz`, `GSE138027_metas.csv.gz` | Supplementary files on the [GSE138027](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138027) page (Sommerfeld et al., *Sci Immunol* 2019, sorted macrophages) |
| `data/provenance/GSE175889_soft/GSE175889_family.soft.gz` | GEO SOFT family file of GSE175889 (sample ages) |
| `data/provenance/cherry2021/NIHMS1718425-supplement-Supplementary_Table_2.xlsx`, `..._Table_5.csv` | Cherry et al. 2021 (PMC9894531) Supplementary Tables 2 and 5, PMC Open Access |

`data/SHA256SUMS` (tracked in git) stores the SHA-256 hash of every input file used by the published run. Verify a fresh download with:

```bash
python scripts/checksum_inputs.py --check
```

or:

```bash
shasum -a 256 -c data/SHA256SUMS
```

Because the HCOP orthology table is updated upstream, a fresh download may not match the recorded hash; each run records the hashes it actually used in `results_v3/run_info.json`.

## Run

Run the full sequence in order:

```bash
python scripts/run_all.py --with-decoupler --require-clean # analyses -> results_v3/
python scripts/run_provenance.py                           # Provenance Audit -> results_v3/provenance/
python scripts/collect_numbers.py                          # ledger: results_v3/numbers_for_manuscript.csv
python scripts/make_figures.py                             # results_v3/figures/
python scripts/export_supplementary.py                     # manuscript/supplementary_tables/ (Tables S1-S8 + README)
python scripts/export_release.py --label vX.Y.Z            # release/fbr-meta-vX.Y.Z/ + SHA256SUMS
```

Expected runtime for the full pipeline is about 40 minutes on an Apple silicon Mac.

Notes on flags and ordering:

- `--with-decoupler` downloads PROGENy and CollecTRI networks from OmniPath and requires a network connection; omit it to skip that step.
- `--require-clean` refuses to start on a working tree with uncommitted or untracked changes; without it, a dirty working tree logs a warning only.
- `run_provenance.py` must run after `run_all.py` and before `collect_numbers.py`, which refuses missing or stale provenance outputs. It verifies its inputs against `data/SHA256SUMS`, caches heavy parses under `cache/provenance/` (gitignored, keyed on input hashes, provenance/QC config, and schema version; pass `--no-cache` to recompute), and rewrites its small outputs on every run.
- `export_release.py` verifies the archival bundle using `python scripts/export_release.py --verify <bundle>` or `sha256sum -c SHA256SUMS` inside the bundle directory.

## Output files

Main outputs are written to `results_v3/`:

| File | Contents |
| --- | --- |
| `DE_all_genes_all_datasets.csv` | Every tested gene, every GSE175889 dataset and contrast |
| `fibroblast_1wk_vs_6wk.csv` | Persistent, resolved (no longer significant at 6 wk), late and reversed fibroblast genes, with genes below detection at one time point counted separately |
| `pathway_enrichment_hallmark.csv` | Hallmark enrichment for the sorted datasets |
| `hallmark_mouse_coverage.csv` | How many genes of each Hallmark set map to a mouse ortholog |
| `provenance/` | Provenance Audit: GSE138027 Cross-Deposit Identity, CD45 age audit, Naive Anchor Audit, the two Four-Library Audit Panels, scenario annotations and a summary (Table S8) |
| `meta/` | External-study DE, annotation checks, cross-study recurrence and the severity axis |
| `robustness/` | Sensitivity analyses, listed below |
| `numbers_for_manuscript.csv` | Every number quoted in the manuscript, with its source file |
| `figures/` | Figures 1 to 3, Figures S1 and S2, and figure legends |
| `run_info.json` | Run id, start/finish times and `completed`, package versions, git commit and whether the tree had uncommitted changes, whether decoupler ran, and SHA-256 hashes of the config and every input file |
| `run_manifest.json` | Every file this run's scripts wrote (path, SHA-256, producing script); the release bundle's inventory |

Library-level cell-type proportions per condition across all datasets are also written to `results_v3/cell_proportions_by_condition.csv`.

Robustness outputs are written to `results_v3/robustness/`. Files that depend on the GSE175889 sample labels carry a `label_scenario` column (`as_deposited` is primary; see `docs/adr/0010`):

| File | Contents |
| --- | --- |
| `pseudobulk_macrophage_GSE175889.csv`, `pseudobulk_counts_*.csv`, `pseudobulk_meta_*.csv` | Library-level pseudobulk DESeq2 for macrophages across the three GSE175889 library sets (`docs/adr/0003`) |
| `macrophage_severity_gene_support.csv` | Whether each macrophage severity gene holds in every library set and the pseudobulk |
| `severity_gene_support_GSE227908_4wk.csv` | Whether the severity genes hold in GSE227908's 4-week pair |
| `cross_study_pair_stats.csv` | Severity-axis overlap: raw 2x2 counts, Haldane odds ratio with Woolf CI, and the detection-matched null |
| `label_scenario_summary.csv` | Headline severity and implant-vs-saline results side by side for each label scenario |
| `gse175889_label_permutation_audit.csv`, `gse175889_contrast_rotation_audit.csv`, `fibroblast_label_permutation_audit.csv` | Six-permutation label audits (macrophage and fibroblast) and per-contrast correlations of each rotation |
| `macrophage_library_pair_rho.csv` | Correlation of condition effects between macrophage library sets |
| `monocyte_filter_independent_retention.csv`, `sensitivity_monocyte_filtered_independent_DE.csv` | Monocyte-filter sensitivity with the panel disjoint from the severity genes, across cutoffs |
| `monocyte_filter_retention.csv`, `sensitivity_monocyte_filtered_DE.csv` | The same with the original filter panel |
| `fibroblast_noncycling_DE.csv` | Fibroblast DE with cycling cells removed |
| `downsampling_de_stability.csv`, `downsampling_gene_stability.csv`, `downsampling_overlap_stability.csv` | Direction-aware DE retention when larger groups are downsampled to the smaller group's size |
| `doublet_summary.csv`, `doublet_removed_per_gene.csv` | Scrublet doublet-removal sensitivity at three expected doublet rates |
| `contaminant_source_fraction.csv`, `contaminant_source_per_gene.csv`, `contaminant_source_tipping.csv` | Neutrophil contamination sensitivity: estimated fraction per library, per-gene effect, and the Tipping Fraction at which each severity gene loses its expected direction (`docs/adr/0011`) |
| `annotation_reassignment.csv`, `annotation_sensitivity_per_gene.csv`, `mural_reassignment.csv` | Annotation sensitivity (`S100a8/9` neutrophil markers dropped) and cells moved to the mural label |
| `fibroblast_<network>.csv` | PROGENy and CollecTRI activity for sorted fibroblasts; only with `--with-decoupler` |

Exported supplementary tables in `manuscript/supplementary_tables/`:

- `Table_S1_macrophage_severity_gene_support.csv`: Per-gene agreement and reversal counts for the 37 candidate macrophage severity genes across GSE175889 `Macrophage_sorted`, `CD45_young`, `CD45_old`, and library-level pseudobulk DESeq2.
- `Table_S2_severity_gene_support_GSE227908_4wk.csv`: GSE227908 2-week discovery and 4-week comparison fold changes and symmetric agreement/reversal flags for the 37 macrophage and 6 fibroblast candidate genes.
- `Table_S3_implant_vs_saline_macrophage.csv`: Per-library-set fold changes and cross-set agreement counts across all 6,071 tested macrophage genes for GSE175889 `PCL_vs_Saline` and `ECM_vs_Saline`.
- `Table_S4_pathway_enrichment_hallmark.csv`: Full HCOP-translated MSigDB Hallmark enrichment results (600 contrast-direction-pathway tests; 58 significant macrophage hits and 58 significant fibroblast hits at FDR < 0.05).
- `Table_S5_numbers_for_manuscript.csv`: Complete 757-entry Manuscript Number Ledger mapping every quantitative value to its source output table and filter.
- `Table_S6_label_scenario_summary.csv`: Severity-overlap, implant-vs-saline, and pseudobulk results across the three label scenarios.
- `Table_S7_contaminant_source_tipping.csv`: Per-gene tipping fractions from the neutrophil contaminant-source sensitivity bound.
- `Table_S8_provenance_audit.csv`: Summary of the four-part GSE175889 sample-identity provenance audit.

All thresholds, marker panels, and seeds live in `config.yaml`.

## Reproducibility

- **Pinned environment and configuration:** `environment.lock.yml` pins the exact `osx-arm64` conda and pip packages that produced `results_v3/`. All analysis parameters and deterministic seeds (`random_state = 0`) are stored in `config.yaml`.
- **Input checksums:** `data/SHA256SUMS` tracks the SHA-256 digest of every public input file. `scripts/checksum_inputs.py --check` validates fresh downloads, and `results_v3/run_info.json` records the SHA-256 hashes of `config.yaml` and every input file actually read during the run.
- **Run info and manifest:** `results_v3/run_info.json` is written at startup with `completed: false` and rewritten with `completed: true` only after every output finishes, preventing crashed runs from being mistaken for complete runs. Every script in the pipeline logs the paths and SHA-256 digests of the files it writes in `results_v3/run_manifest.json`, tied to `run_info.json` by `run_id`. `scripts/export_release.py` builds the archival release bundle from only those recorded files (gzipped results CSVs, `run_info.json`, `run_manifest.json`, ledger, figures, supplementary tables, `config.yaml`, `release_info.json`, and `SHA256SUMS`), ignoring leftover files from earlier runs and refusing to package unless the run completed on a clean tree with the current `config.yaml`, all recorded files match, the supplementary ledger matches the results ledger, and later commits touch only that run's outputs.
- **Number ledger:** Every quantitative value cited in the manuscript and figures is collected programmatically into `results_v3/numbers_for_manuscript.csv` (757 entries; also exported as `Table_S5_numbers_for_manuscript.csv`), mapping each number to its source table and filter.
- **Private Numba cache (`docs/adr/0013`):** `run_all.py` and `run_provenance.py` compile Numba kernels into a fresh private temporary directory set as `NUMBA_CACHE_DIR` before importing `scanpy` or `decoupler` (shared with child processes and deleted on exit) rather than loading cached machine code from `site-packages`, which could crash or corrupt `scanpy`'s Wilcoxon ranks once `decoupler` was imported. Any inherited `NUMBA_CACHE_DIR` is ignored with a warning. Fresh compilation adds about one minute per run and is logged in `run_info.json` (`numba_cache`).
- **Startup Wilcoxon self-check:** Before writing any outputs, `run_all.py` checks `scanpy`'s Wilcoxon rank-sum output against SciPy on a fixed test array and aborts on any mismatch, logging the result in `run_info.json` (`wilcoxon_self_check`).
- **Repository history note:** This repository was started fresh for the release, so the commit hash in `results_v3/run_info.json` refers to the private development repository.

## Limitations

1. **Single sequencing library per condition:** Every public cohort examined here deposits one sequencing library per condition rather than per-animal biological replicate libraries. Pooling tissue from multiple animals into one library (as in GSE227908, which builds four libraries from 20 mice) leaves animal-to-animal variance inseparable from library-level technical variance, so cell-level Wilcoxon p-values are used strictly for within-study ranking.
2. **Exploratory fibroblast results:** The library-level pseudobulk model covers GSE175889 macrophages only (across three library sets). Fibroblasts have one library set per time point with no library-level test and no 6-week macrophage counterpart, so all fibroblast results (Hallmark enrichment, activity inference, cross-study severity comparison, and 1-to-6-week persistence) are exploratory.
3. **Unresolved GSE175889 sample-identity discordance:** `Macrophage_sorted` (2019 10x Chromium) and the CD45-enriched sets (2021 Drop-seq) disagree under deposited labels; condition and platform/cohort remain partly confounded, and `CD45_young` vs. `CD45_old` conflates host age with library-set differences.
4. **Filtered cell-only matrices:** GEO deposits filtered cell-only matrices without empty droplets for GSE175889 and GSE227908, preventing SoupX or CellBender ambient-RNA modeling. The neutrophil contaminant-source check bounds directional stability rather than correcting ambient RNA.
5. **Cross-study working assumption and design heterogeneity:** Pairing PCL vs. ECM (chemistry, quadriceps muscle injury, 1 week) with mechanically stimulated vs. standard silicone (mechanical force, subcutaneous capsule, 2 weeks) is an explicit working assumption rather than a single shared biological axis. Studies differ in implant site, time point, and droplet platform (Drop-seq vs. 10x Chromium), and GSE227908 has no implant-free control.
6. **Human-to-mouse Hallmark translation:** HCOP 1:1 orthology (`min_evidence >= 3`) maps 94.4% (6,913 of 7,322) of human MSigDB Hallmark entries to mouse; genes without a qualifying 1:1 mouse ortholog drop out of their sets (`results_v3/hallmark_mouse_coverage.csv` records per-set coverage).

## Development

Run linting and tests with:

```bash
ruff check .
pytest -q                 # includes the end-to-end smoke test
pytest -q -m "not smoke"  # unit tests only
```

The smoke test (`tests/test_smoke.py`, pytest marker `smoke`) runs `run_all.py`, `run_provenance.py`, `collect_numbers.py`, `make_figures.py`, and `export_supplementary.py` end to end on tiny synthetic inputs (`tests/smoke_fixtures.py`) in a few minutes. Continuous integration runs it on every push.

## Citation

Machine-readable citation metadata are in `CITATION.cff`. The bioRxiv preprint link and archive DOI will be added once posted.

When reusing the underlying datasets or methods, cite the original studies and tools:

- Cherry C et al. *Nat Biomed Eng*. 2021;5(10):1228-1238. [doi:10.1038/s41551-021-00770-5](https://doi.org/10.1038/s41551-021-00770-5) (GSE175889)
- Sommerfeld SD et al. *Sci Immunol*. 2019;4(40):eaax4783. [doi:10.1126/sciimmunol.aax4783](https://doi.org/10.1126/sciimmunol.aax4783) (GSE138027)
- Kim YS et al. *J Invest Dermatol*. 2022;142(12):3232-3242.e16. [doi:10.1016/j.jid.2022.06.014](https://doi.org/10.1016/j.jid.2022.06.014) (GSE203099)
- Padmanabhan J et al. *Nat Biomed Eng*. 2023;7(11):1419-1436. [doi:10.1038/s41551-023-01091-5](https://doi.org/10.1038/s41551-023-01091-5) (GSE227908)
- Liang NE et al. *Biology*. 2024;13(7):540. [doi:10.3390/biology13070540](https://doi.org/10.3390/biology13070540)

## License

MIT License. See `LICENSE`.

## Contact

For questions, bug reports, or comments on the code or results, please open an issue on this GitHub repository.
