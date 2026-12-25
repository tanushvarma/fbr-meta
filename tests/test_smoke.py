"""End-to-end smoke test: the full ``run_all.py`` main() path on tiny synthetic inputs, then the downstream scripts.

Exercises every analysis block (annotation, DE, pseudobulk, robustness and Label Scenario outputs) with small sizes,
followed by ``checksum_inputs.py``, ``run_provenance.py`` (pinned; fresh, then from its cache),
``collect_numbers.py``, ``make_figures.py`` and ``export_supplementary.py`` on the run's outputs, and a byte-identity
regression of every pre-existing output against a control run without the Provenance Audit."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
pytestmark = pytest.mark.smoke

pytest.importorskip("pydeseq2")


# Put src/ first on sys.path without PYTHONPATH, which breaks on checkout paths that contain ":".
LAUNCH = (
    "import runpy, sys; sys.path.insert(0, sys.argv.pop(1)); sys.argv.pop(0); "
    "runpy.run_path(sys.argv[0], run_name='__main__')"
)


def _run(script: str, *args: str, cwd: Path) -> None:
    env = {**os.environ}
    env.setdefault("MPLCONFIGDIR", str(cwd / ".mplcache"))
    cmd = [sys.executable, "-c", LAUNCH, str(ROOT / "src"), str(ROOT / "scripts" / script), *args]
    proc = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    assert proc.returncode == 0, f"{script} failed:\n{proc.stdout[-3000:]}\n{proc.stderr[-6000:]}"


def test_pipeline_end_to_end_on_synthetic_inputs(tmp_path):
    from smoke_fixtures import write_inputs

    config = write_inputs(tmp_path)
    out = tmp_path / "out"
    _run("run_all.py", "--config", str(config), "--out", str(out), cwd=tmp_path)

    info = json.loads((out / "run_info.json").read_text())
    assert info["completed"] is True and info["finished_at"]
    assert info["numba_cache"]["private"] is True  # run as a script: a fresh Numba cache (ADR-0013)
    assert info["wilcoxon_self_check"]["passed"] is True
    for rel in [
        "DE_all_genes_all_datasets.csv",
        "DE_fibroblast_6wk_all_genes.csv",
        "pathway_enrichment_hallmark.csv",
        "meta/meta_severity_axis.csv",
        "robustness/label_scenario_summary.csv",
        "robustness/contaminant_source_tipping.csv",
        "robustness/pseudobulk_macrophage_GSE175889.csv",
        "robustness/gse175889_contrast_rotation_audit.csv",
    ]:
        assert (out / rel).is_file(), rel
        assert len(pd.read_csv(out / rel)) > 0, rel

    # Control for the byte-identity regression (code-track-interface: the Provenance Audit changes no existing
    # output): a copy of the run before any provenance stage, plus every run_all file's bytes.
    control = tmp_path / "control"
    shutil.copytree(out, control)
    run_all_files = [e["path"] for e in json.loads((out / "run_manifest.json").read_text())["files"]]
    run_all_bytes = {rel: (out / rel).read_bytes() for rel in run_all_files}

    # Provenance Audit: a fresh parse, then a cache hit, must give byte-identical outputs (and re-claim them).
    # Pinned, as a release requires: checksum_inputs.py pins every input, then the audit verifies them.
    _run("checksum_inputs.py", "--config", str(config), cwd=tmp_path)
    prov_args = ("--config", str(config), "--out", str(out), "--cache", str(tmp_path / "cache"))
    _run("run_provenance.py", *prov_args, cwd=tmp_path)
    prov = out / "provenance"
    first = {p.name: p.read_bytes() for p in sorted(prov.iterdir())}
    assert len(first) == 8
    _run("run_provenance.py", *prov_args, cwd=tmp_path)
    assert {p.name: p.read_bytes() for p in sorted(prov.iterdir())} == first
    summary = json.loads(first["provenance_summary.json"])
    assert summary["gse138027_outcome"] == "diagonal_identical"
    assert summary["existing_six_permutation_audit_reproduced"] is True
    identity = pd.read_csv(prov / "gse138027_identity.csv")
    assert identity["identical_modulo_zero_genes"].sum() == 3
    assert not identity["identical_exact_shape"].any()  # the extra all-zero 2019 gene

    _run("collect_numbers.py", "--config", str(config), "--out", str(out), cwd=tmp_path)
    ledger = pd.read_csv(out / "numbers_for_manuscript.csv")
    assert len(ledger) > 100 and not ledger.duplicated(["key", "label_scenario"]).any()

    _run("make_figures.py", "--config", str(config), "--out", str(out), cwd=tmp_path)
    for fig in ["figure1_material_programs", "figure2_severity_axis", "figure3_fibroblast_persistence"]:
        assert (out / "figures" / f"{fig}.png").stat().st_size > 0

    supp = tmp_path / "supp"
    _run("export_supplementary.py", "--config", str(config), "--results", str(out), "--dest", str(supp), cwd=tmp_path)
    assert (supp / "Table_S8_provenance_audit.csv").read_bytes() == (prov / "provenance_summary.csv").read_bytes()
    s5 = supp / "Table_S5_numbers_for_manuscript.csv"
    assert s5.read_bytes() == (out / "numbers_for_manuscript.csv").read_bytes()

    # Every producer recorded its outputs in the run manifest: the release inventory is complete, every checksum
    # matches, and nothing in the output directories is unaccounted for.
    import importlib.util

    spec = importlib.util.spec_from_file_location("export_release", ROOT / "scripts" / "export_release.py")
    er = importlib.util.module_from_spec(spec)
    sys.modules["export_release"] = er
    spec.loader.exec_module(er)
    manifest = json.loads((out / "run_manifest.json").read_text())
    assert manifest["run_id"] == info["run_id"]
    assert {e["producer"] for e in manifest["files"]} == {
        "run_all",
        "provenance",
        "collect_numbers",
        "make_figures",
        "export_supplementary",
    }
    entries, stale, problems = er.check_outputs(out, supp, info)
    assert problems == [] and stale == []

    # Byte-identity regression: run_all outputs (incl. label_scenario_summary.csv), S6, Figure S1 and every
    # pre-existing ledger row (audit.* / audit_contrast.* included) are exactly what they are without the audit.
    assert {rel: (out / rel).read_bytes() for rel in run_all_files} == run_all_bytes
    s6 = supp / "Table_S6_label_scenario_summary.csv"
    assert s6.read_bytes() == run_all_bytes["robustness/label_scenario_summary.csv"]
    assert "provenance" not in s6.read_text()
    _control_numbers_without_provenance(control, config)
    full = pd.read_csv(out / "numbers_for_manuscript.csv", dtype=str, keep_default_na=False)
    ctrl = pd.read_csv(control / "numbers_for_manuscript.csv", dtype=str, keep_default_na=False)
    added = full[~full["key"].isin(set(ctrl["key"]))]
    assert added["key"].str.match(r"(provenance|age_audit|naive_audit)\.").all() and len(added) > 0
    assert full[full["key"].isin(set(ctrl["key"]))].reset_index(drop=True).equals(ctrl)
    audit = ctrl["key"].str.match(r"audit(_contrast)?\.")
    assert audit.sum() > 0
    from fbr_meta.config import label_scenarios, load_config
    from fbr_meta.figures import figure_s1

    figure_s1(control, control / "figures_ctrl", scenario=label_scenarios(load_config(config)).primary)
    name = "figure_s1_library_discordance.png"
    assert (out / "figures" / name).read_bytes() == (control / "figures_ctrl" / name).read_bytes()


def _control_numbers_without_provenance(out: Path, config: Path) -> None:
    """collect_numbers.py on a pre-provenance copy with only the provenance keys switched off."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("collect_numbers_ctrl", ROOT / "scripts" / "collect_numbers.py")
    cn = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cn)
    cn.provenance = lambda n: None
    argv = sys.argv
    sys.argv = ["collect_numbers.py", "--config", str(config), "--out", str(out)]
    try:
        cn.main()
    finally:
        sys.argv = argv
