---
status: accepted
---

# GSE203099 Is an Annotation Check Only

`GSE203099` (Kim et al., J Invest Dermatol 2022) compares sponge and silk implants in the peritoneum. The Severity Axis
needs each study's contrast oriented from the less to the more fibrotic implant, and neither Kim et al. nor Liang et al.
(Biology 2024, which reanalysed the same data) ranks sponge vs silk by fibrosis; Kim et al. report the same
epithelioid and giant-cell programs in both. Choosing a direction because it agrees with the other studies would be
circular, and the thioglycollate `Control` cannot serve as an implant control (ADR-0002). So the study is used only to
check the Cluster-Level Annotation against the authors' labels.

## Consequences

- `config.yaml` sets `external_studies.GSE203099.contrasts: {}`; `run_all.py` skips DE for studies without contrasts,
  so `meta/DE_GSE203099.csv` is no longer written and GSE203099 is absent from `meta/meta_all_contrasts_long.csv`.
- `meta/annotation_vs_authors_GSE203099.csv` and the GSE203099 cell counts are still produced.
- If a source that ranks sponge vs silk by fibrosis turns up, add `Sponge_vs_Silk` back with that sign on the Severity Axis.
