from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

DEFAULT_CONFIG = Path(__file__).resolve().parents[2] / "config.yaml"


def load_config(path: Path | None = None) -> dict[str, Any]:
    import yaml

    cfg_path = Path(path) if path is not None else DEFAULT_CONFIG
    with cfg_path.open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def parse_contrast(name: str) -> tuple[str, str]:
    """``"<group>_vs_<ref>"`` -> ``(group, ref)``."""
    parts = name.split("_vs_")
    if len(parts) != 2 or not all(parts):
        raise ValueError(f"Contrast name must be '<group>_vs_<ref>', got {name!r}")
    return parts[0], parts[1]


@dataclass(frozen=True)
class AxisContrast:
    """One study's contrast on a cross-study axis; ``sign`` = +1 if ``group`` is the more-fibrotic condition."""

    study: str
    contrast: str
    sign: int
    group: str
    ref: str


def axis_contrasts(cfg: dict[str, Any], axis: str = "severity") -> list[AxisContrast]:
    """Resolve ``cross_study_axes[axis]``, the only source of severity contrasts and signs."""
    items = []
    for study, contrast, sign in cfg["cross_study_axes"][axis]:
        # Check the value itself, not int(sign): int() truncates, so -1.5 would pass as -1.
        if isinstance(sign, bool) or not isinstance(sign, (int, float)) or sign not in (1, -1):
            raise ValueError(f"cross_study_axes.{axis}: sign for {study} {contrast} must be +1 or -1, got {sign!r}")
        group, ref = parse_contrast(contrast)
        items.append(AxisContrast(str(study), str(contrast), int(sign), group, ref))
    return items


def downsampling_contrasts(cfg: dict[str, Any]) -> list[tuple[str, str, str]]:
    """Resolve ``robustness.downsampling_contrasts`` -> ``[(name, group, ref)]``; ``name`` must match group/ref."""
    out = []
    for item in cfg["robustness"]["downsampling_contrasts"]:
        name, group, ref = item["name"], item["group"], item["ref"]
        if parse_contrast(name) != (group, ref):
            raise ValueError(f"robustness.downsampling_contrasts: {name!r} does not match group={group}, ref={ref}")
        out.append((name, group, ref))
    return out


# Label Scenarios (ADR-0010). Rows of a mixed output table that no Label Scenario can change carry this value.
SCENARIO_INDEPENDENT = "scenario_independent"
KNOWN_LABEL_SCENARIOS = ("as_deposited", "cd45_rotated", "sorted_rotated")
REFERENCE_LABEL_SCENARIO = "as_deposited"


@dataclass(frozen=True)
class LabelScenarios:
    """Validated ``gse175889`` label-scenario settings.

    ``rotation`` is ``audit_rotation`` in the label audit's own notation (``mapping_ref_to_target``): the
    ``sorted_set`` (reference) label -> the deposited label of the ``cd45_sets`` (target) library it is paired
    with. ``cd45_rotated`` therefore relabels each CD45 library by the INVERSE (its deposited label -> the sorted
    label it pairs with) and ``sorted_rotated`` relabels the sorted libraries by ``rotation`` itself; both give
    the same sorted<->CD45 library pairing."""

    scenarios: tuple[str, ...]
    primary: str
    rotation: dict[str, str]
    sorted_set: str
    cd45_sets: tuple[str, ...]

    def condition_map(self, library_set: str, scenario: str) -> dict[str, str]:
        """Deposited condition label -> label under ``scenario`` for ``library_set`` (identity when unaffected)."""
        if scenario not in self.scenarios:
            raise ValueError(f"Unknown label scenario {scenario!r}; configured: {list(self.scenarios)}")
        identity = {c: c for c in self.rotation}
        if scenario == "cd45_rotated" and library_set in self.cd45_sets:
            return {target: ref for ref, target in self.rotation.items()}
        if scenario == "sorted_rotated" and library_set == self.sorted_set:
            return dict(self.rotation)
        return identity


def label_scenarios(cfg: dict[str, Any]) -> LabelScenarios:
    """Resolve and validate ``gse175889.label_scenarios``, ``primary_label_scenario`` and ``audit_rotation``.

    The sorted set is ``gse175889.primary.Macrophage``; the CD45 sets are every other Macrophage-target set."""
    g = cfg["gse175889"]
    scenarios = tuple(str(s) for s in g["label_scenarios"])
    unknown = sorted(set(scenarios) - set(KNOWN_LABEL_SCENARIOS))
    if unknown or len(set(scenarios)) != len(scenarios):
        raise ValueError(
            f"gse175889.label_scenarios must be distinct values of {KNOWN_LABEL_SCENARIOS}; got {scenarios}"
        )
    if REFERENCE_LABEL_SCENARIO not in scenarios:
        raise ValueError(f"gse175889.label_scenarios must include {REFERENCE_LABEL_SCENARIO!r}")
    primary = str(g["primary_label_scenario"])
    if primary not in scenarios:
        raise ValueError(f"gse175889.primary_label_scenario {primary!r} is not one of {scenarios}")

    sorted_set = str(g["primary"]["Macrophage"])
    conditions = set(g["datasets"][sorted_set]["samples"])
    rotation = {str(k): str(v) for k, v in g["audit_rotation"].items()}
    if set(rotation) != conditions or set(rotation.values()) != conditions:
        raise ValueError(
            f"gse175889.audit_rotation must be a permutation of the conditions {sorted(conditions)}; got {rotation}"
        )
    cd45_sets = tuple(
        name for name, spec in g["datasets"].items() if spec["target"] == "Macrophage" and name != sorted_set
    )
    for name in cd45_sets:
        if set(g["datasets"][name]["samples"]) != conditions:
            raise ValueError(f"gse175889.datasets.{name}: conditions differ from {sorted_set}'s {sorted(conditions)}")
    return LabelScenarios(scenarios, primary, rotation, sorted_set, cd45_sets)
