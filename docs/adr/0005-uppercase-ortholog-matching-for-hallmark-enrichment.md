---
status: superseded by ADR-0007
---

# Upper-Case Symbol Matching for MSigDB Hallmark Enrichment

`hallmark_enrichment()` maps mouse gene symbols to human MSigDB Hallmark sets by upper-casing gene names and running one-sided Fisher exact tests against each contrast's tested-gene universe, rather than adding a live BioMart or external ortholog database dependency. This keeps enrichment deterministic, fast, and 100% offline from a single local `.gmt` file, at the known cost of missing mouse-specific gene nomenclature (notably `H2-*` MHC genes).

## Consequences

- Immune and antigen-presentation Hallmark sets (which rely heavily on MHC genes such as `H2-Aa`) are systematically under-counted; this limitation must remain documented in `README.md` and the manuscript methods.
- Replacing upper-casing with an ortholog table later requires shipping a versioned static mapping file rather than live web queries so offline reproducibility is preserved.
