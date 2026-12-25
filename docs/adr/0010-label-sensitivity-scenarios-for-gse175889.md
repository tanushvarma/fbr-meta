---
status: accepted
---

# Label Sensitivity Scenarios for GSE175889 Library Sets

The six-permutation label audit ranks the as-deposited condition labels of `CD45_young` and `CD45_old` 5th and 6th of 6 against `Macrophage_sorted`, but a transcriptomic similarity ranking cannot tell which Library Set is mislabelled, or whether any is. We therefore run every label-dependent analysis under three Label Scenarios — `as_deposited`, `cd45_rotated` (`CD45_young` and `CD45_old` relabelled: deposited ECM read as Saline, PCL as ECM, Saline as PCL) and `sorted_rotated` (`Macrophage_sorted` relabelled: deposited ECM read as PCL, PCL as Saline, Saline as ECM, recomputing the severity axis and everything downstream) — and report them side by side. Both rotated scenarios pair the same sorted and CD45 libraries. The relabellings are `LabelScenarios.condition_map` applied to `gse175889.audit_rotation`, which is the source of truth if this text and the config ever disagree. `as_deposited` is the Primary Label Scenario, chosen by `gse175889.primary_label_scenario`, until depositor records say otherwise. Rotated scenarios are label sensitivity analyses, never "corrected" labels, and GSE227908 concordance is reported per scenario but never used to choose one (that would be circular).

## Considered Options

- Text-only caveat on CD45-dependent claims: rejected, numbers would still silently assume one labelling.
- Excluding CD45 sets until the depositors reply: rejected, pseudobulk becomes impossible (3 samples, 0 residual df) and the audit loses its evidence.
- Rotating only the CD45 sets: rejected, it assumes `Macrophage_sorted` is correct, the same one-sidedness the audit cannot justify.

## Consequences

- This amends how ADR-0003 (pseudobulk) and ADR-0008 (implant-vs-saline agreement) use the CD45 sets: both now run per scenario.
- Every ledger entry and scenario-dependent output carries `label_scenario`; figures read the primary scenario.
- The fibroblast Library Sets (`Fibroblast_sorted` vs `Fibroblast_sorted_6wk`) get the same audit, as a diagnostic only.
