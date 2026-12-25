---
status: accepted
---

# Config-Driven `fbr_meta` Package and `decoupler < 2` Pin

We refactored the standalone v1 analysis scripts (not included in this repository) into a single `src/fbr_meta/` package orchestrated by `scripts/run_all.py` and parameterized entirely by `config.yaml`, while pinning `decoupler` 1.x (now `>=1.9,<2`, see ADR-0006) behind an opt-in `--with-decoupler` flag. Centralizing markers, thresholds, and sample mappings prevents silent parameter drift between tables and manuscript figures, while pinning `decoupler` 1.x avoids breaking API changes in `decoupler` 2.x and keeps the core pipeline executable offline without OmniPath network access.

## Consequences

- Every run writes `results_v3/run_info.json` with the SHA-256 hash of `config.yaml`, git commit, and package versions so manuscript numbers stay traceable.
- Monocyte markers explicitly exclude `Chil3` (Type 2 macrophage marker) and `Hp` (general acute-phase inflammatory gene) inside `config.yaml`; changes to marker panels must happen only in `config.yaml`.
