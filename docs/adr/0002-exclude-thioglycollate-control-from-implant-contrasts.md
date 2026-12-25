---
status: accepted
---

# Exclude GSE203099 Thioglycollate Control from Implant-vs-Control Contrasts

We still load `GSE203099`'s `Control` sample (`GSM6153772`) so our Cluster-Level Annotation can be validated against the original authors' cell-type labels, but we deliberately exclude it from `Implant-vs-Control` differential expression contrasts. `GSM6153772` consists of thioglycollate-elicited peritoneal macrophages rather than native implant-site tissue, so contrasting implanted tissue macrophages against it conflates anatomical origin and chemical elicitation with biomaterial response.

## Consequences

- `GSE203099` contributes only the author-label annotation concordance check (its `Sponge_vs_Silk` contrast was dropped by ADR-0009) (`annotation_vs_authors_GSE203099.csv`).
- Do not add `Sponge_vs_Control` or `Silk_vs_Control` to any implant-vs-saline or cross-study comparison in `config.yaml` (the implant-vs-saline genes are `GSE175889`-only; ADR-0008).
