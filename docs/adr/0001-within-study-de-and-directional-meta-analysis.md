---
status: accepted
---

# Within-Study DE and Directional Cross-Study Meta-Analysis

Each GEO study is preprocessed, annotated, and tested for differential expression independently, and cross-study meta-analysis compares only signed fold-change directions along the `Severity Axis` (the implant-vs-saline comparison is within `GSE175889` only; see ADR-0008) rather than integrating raw count matrices across cohorts. The three cohorts span different sequencing platforms (Drop-seq and 10x Chromium), anatomical implant sites, and time points; batch-correction algorithms risk distorting true scaffold biology into technical residuals or leaking condition effects across studies.

## Consequences

- No cross-study integrated UMAP or combined count matrix is produced.
- Claims of cross-study conservation rest on directional recurrence, rank correlation (Spearman rho), and directional overlap Fisher tests across shared tested genes.
