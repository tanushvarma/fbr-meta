---
status: accepted
---

# Translate Hallmark Sets to Mouse via the Pinned HCOP File

Supersedes ADR-0005. Hallmark enrichment now translates the human MSigDB Hallmark sets into mouse symbols with the same
pinned `human_mouse_hcop_fifteen_column.txt.gz` that ADR-0006 uses for PROGENy and CollecTRI, and with the same rule
decoupler 1.9 applies through liana: keep HCOP pairs backed by at least 3 databases (`min_evidence=3`), de-duplicate
repeated pairs, then drop human genes left with more than one mouse ortholog (`one_to_many=1`). Upper-casing mouse
symbols used one orthology for the pathway networks and another for the gene sets, and it missed genes whose mouse
names differ from the human ones (for example `HLA-DRA` -> `H2-Ea`).

## Consequences

- `load_hcop_human_to_mouse()` and `translate_gene_sets()` in `fbr_meta.enrichment` build the mouse sets; `hallmark_enrichment()`
  matches mouse symbols exactly and no longer upper-cases.
- The HCOP file is now required for every run, not only `--with-decoupler`.
- Human genes without a qualifying ortholog drop out of their set. `results_v3/hallmark_mouse_coverage.csv` and the
  `hallmark.*` keys in `numbers_for_manuscript.csv` report how many, for the methods section.
- The test universe is unchanged: every gene tested in that contrast.
