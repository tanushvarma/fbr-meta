---
status: accepted
---

# Library-Level Pseudobulk DESeq2 for Inferential Claims

Every cohort has a single sequencing library per condition, so single-cell Wilcoxon p-values capture cell-to-cell variability rather than biological replication across animals (pseudoreplication). We retain cell-level Wilcoxon tests strictly to rank candidate genes and test cross-study directional agreement, while adding Library-Level Pseudobulk DESeq2 (`~ library_set + condition`) across `GSE175889`'s three macrophage Library Sets (`Macrophage_sorted`, `CD45_young`, `CD45_old`) as an explicit robustness check.

## Consequences

- `preprocess()` preserves raw unnormalized counts in `adata.layers["counts"]` specifically so pseudobulk aggregation sums integer counts rather than log-normalized values.
- `run_pseudobulk_deseq()` dynamically switches between `design_factors` (`pydeseq2 < 0.5`) and formula `design="~library_set + condition"` (`pydeseq2 >= 0.5`).
- Because `Macrophage_sorted` originates from a separate prior experiment, `diagnose_label_alignment()` and `library_pair_rho()` audit agreement across the three macrophage Library Sets alongside pseudobulk results.
