---
status: accepted
---

# Contamination Sensitivity Without Empty Droplets

GEO deposits only filtered matrices, so no true ambient (empty-droplet) profile exists for SoupX or CellBender. The earlier pool-profile subtraction estimated its "soup" from the macrophages it corrected, which normalisation then cancelled, so it could not detect contamination. We replace it with a Contaminant-Source Sensitivity Bound: a neutrophil source profile (for `Macrophage_sorted`, the summed counts of the 42 neutrophils in the sorted PCL library, the only sorted library containing neutrophils; for GSE227908, each library's own neutrophils, or the study's pooled neutrophils for a library with fewer than `min_source_cells`), a per-library fraction anchored on Anchor Markers disjoint from the severity genes, and a per-gene Tipping Fraction under symmetric and more-fibrotic-only contamination. Scrublet runs on the full physical library before cell-type subsetting, calling doublets at ×0.5/×1/×2 the 10x expected rate, with an "indeterminate" outcome when scores do not separate. A separate annotation sensitivity removes `S100a8`/`S100a9` from the Neutrophil panel, because those severity genes otherwise influence which cells count as macrophages.

## Considered Options

- DecontX-style mixture model: rejected, R-only (celda) with no validated Python implementation.
- Tipping-point grid alone: rejected as primary, it gives no sense of which contamination fraction is plausible.
- Fixed Scrublet score threshold (0.25): rejected, arbitrary for these libraries.

## Consequences

- Results are reported per gene (signed log2FC, direction, detection change), with significance descriptive only; "N/N survive" counts are retired.
- The method is a sensitivity bound, not ambient correction, and the manuscript must say so.
