---
status: accepted
---

# Implant-vs-Saline Macrophage Genes Must Agree Across Library Sets

The implant-vs-saline result used to count macrophage genes significant in both `PCL_vs_Saline` and `ECM_vs_Saline`
in `Macrophage_sorted` alone, and was filed as a cross-study "Implant-vs-Control Axis". Both contrasts share that set's
single saline library, so any quirk of that one sample showed up as agreement, and the axis never involved a second
study. `GSE175889` has three macrophage Library Sets (`Macrophage_sorted`, `CD45_young`, `CD45_old`), each with its
own saline library, so a gene now counts only if it is significant in the same direction in both contrasts within at
least `implant_vs_saline.min_library_sets` (2) of them. The 3-of-3 count is reported alongside.

## Consequences

- `implant_vs_saline_sets()` in `fbr_meta.stats` writes `results_v3/implant_vs_saline_macrophage.csv`; the
  `cross_study_axes.implant_vs_control` config block and `meta/meta_macrophage_implant_vs_control.csv` are gone.
- Manuscript keys changed from `implant.mac.n_up_both` and similar to `implant.mac.n_{up,down}_{min,all}_sets`.
- The manuscript must describe these genes as within-study (`GSE175889`), not cross-study or recurrent.
- Fibroblasts have one Library Set at 1 week, so there is no fibroblast version of this check.
