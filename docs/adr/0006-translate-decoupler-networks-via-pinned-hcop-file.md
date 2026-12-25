---
status: accepted
---

# Translate decoupler Networks to Mouse via a Pinned Local HCOP File

decoupler 1.x (pinned by ADR-0004) translates PROGENy and CollecTRI to mouse through liana using a hard-coded
`ftp.ebi.ac.uk/.../hcop/` URL that HGNC has retired (404). Rather than upgrade to decoupler 2.x, we download
`human_mouse_hcop_fifteen_column.txt.gz` once from
`https://storage.googleapis.com/public-download-files/hcop/` into `data/gene_sets/`, reference it from
`config.yaml` (`gene_sets.hcop_mouse`), and have `run_decoupler_activity` call decoupler's unchanged
`organism="mouse"` path from that file's directory; liana skips the download when the file is present.
This keeps decoupler's exact translate-then-select behaviour (PROGENy top-N, CollecTRI complex merging)
without reimplementing it.

## Consequences

- `results_v3/run_info.json` records the SHA-256 of the HCOP file and Hallmark GMT under `input_sha256`.
- Do not "simplify" back to calling `dc.get_progeny(organism="mouse")` outside `run_decoupler_activity`; it will 404.
- `omnipath` and `liana` are declared in the `stats` extra because decoupler 1.x needs them but does not depend on them.
- Orthology can map two human genes onto one mouse gene within a PROGENy pathway (11 surplus edges across 10 pairs, of 7,000, with the
  current HCOP file); we keep the edge with the smallest p-value, PROGENy's own ranking criterion.
