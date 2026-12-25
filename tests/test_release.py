"""Release provenance: run_info lifecycle, new ledger keys, supplementary-table and release-bundle exports."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pandas as pd
import pytest

from fbr_meta.config import DEFAULT_CONFIG, SCENARIO_INDEPENDENT, load_config

ROOT = Path(__file__).resolve().parents[1]


def _load_script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod  # dataclasses resolve their module through sys.modules
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------- run_info lifecycle


@pytest.fixture
def smoke_inputs(tmp_path, monkeypatch):
    """Synthetic inputs + config; cwd = tmp_path so run_all's relative defaults resolve there."""
    from smoke_fixtures import write_inputs

    config = write_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)
    return config


def _run_main(mod, monkeypatch, *args: str) -> None:
    monkeypatch.setattr(sys, "argv", ["run_all.py", *args])
    mod.main()


def test_run_info_written_incomplete_at_start(smoke_inputs, monkeypatch):
    run_all = _load_script("run_all")
    monkeypatch.setattr(run_all, "git_state", lambda: ("abc123", False))

    def boom(*_a, **_k):
        raise RuntimeError("stop after run_info")

    monkeypatch.setattr(run_all, "preprocess", boom)
    with pytest.raises(RuntimeError, match="stop after run_info"):
        _run_main(run_all, monkeypatch, "--config", str(smoke_inputs), "--out", "out")
    info = json.loads(Path("out/run_info.json").read_text())
    assert info["completed"] is False
    assert info["started_at"] and info["finished_at"] is None
    assert info["git_commit"] == "abc123" and info["git_dirty"] is False
    assert info["config_sha256"] == run_all.sha256_file(smoke_inputs)
    assert info["input_sha256"]["hallmark_gmt"] and all(v for v in info["input_sha256"].values())
    assert info["numba_cache"] == {"private": False}  # loaded in-process, not run as a script
    assert info["wilcoxon_self_check"]["passed"] is True


def test_finish_run_info_marks_complete(tmp_path):
    run_all = _load_script("run_all")
    info = {"completed": False, "started_at": "t0", "finished_at": None, "git_commit": "abc"}
    run_all.write_run_info(tmp_path, info)
    run_all.finish_run_info(tmp_path, info)
    done = json.loads((tmp_path / "run_info.json").read_text())
    assert done["completed"] is True and done["finished_at"] and done["started_at"] == "t0"
    assert info["completed"] is False  # the start record is not mutated


def test_require_clean_aborts_on_dirty_tree(smoke_inputs, monkeypatch):
    run_all = _load_script("run_all")
    monkeypatch.setattr(run_all, "git_state", lambda: ("abc123", True))
    Path("out").mkdir()
    Path("out/run_info.json").write_text('{"completed": true}')
    before = sorted(p.relative_to(".").as_posix() for p in Path(".").rglob("*"))
    with pytest.raises(SystemExit, match="require-clean"):
        _run_main(run_all, monkeypatch, "--config", str(smoke_inputs), "--out", "out", "--require-clean")
    # aborted before anything was written (no output dirs, no extracted inputs, no manifest)
    assert sorted(p.relative_to(".").as_posix() for p in Path(".").rglob("*")) == before
    assert json.loads(Path("out/run_info.json").read_text()) == {"completed": True}


def test_git_state_is_read_once_and_reused_in_run_info(smoke_inputs, monkeypatch):
    run_all = _load_script("run_all")
    calls = []
    monkeypatch.setattr(run_all, "git_state", lambda: calls.append(1) or ("abc123", False))
    monkeypatch.setattr(run_all, "preprocess", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("stop")))
    with pytest.raises(RuntimeError, match="stop"):
        _run_main(run_all, monkeypatch, "--config", str(smoke_inputs), "--out", "out")
    info = json.loads(Path("out/run_info.json").read_text())
    manifest = json.loads(Path("out/run_manifest.json").read_text())
    assert calls == [1] and info["git_commit"] == "abc123"
    assert info["run_id"] and manifest == {"run_id": info["run_id"], "files": []}


@pytest.mark.parametrize("state", [("abc", True), (None, None)])
def test_dirty_or_unknown_tree_warns_without_flag(state, caplog):
    run_all = _load_script("run_all")
    run_all.check_git_state(*state, require_clean=False)
    assert "will not be traceable" in caplog.text
    with pytest.raises(SystemExit):
        run_all.check_git_state(*state, require_clean=True)


def test_clean_tree_is_silent(caplog):
    run_all = _load_script("run_all")
    run_all.check_git_state("abc", False, require_clean=True)
    assert caplog.text == ""


def test_git_state_reads_the_code_checkout_not_cwd(tmp_path, monkeypatch):
    run_all = _load_script("run_all")
    monkeypatch.chdir(tmp_path)  # not a git repository
    commit, _ = run_all.git_state()
    if (ROOT / ".git").exists():
        assert commit is not None and len(commit) == 40


# ---------------------------------------------------------------- ledger keys


def _write(out: Path, rel: str, df: pd.DataFrame) -> None:
    (out / rel).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / rel, index=False)


def _ledger(cn, out: Path, *collectors) -> dict[str, object]:
    n = cn.Numbers(out, "as_deposited")
    for fn in collectors:
        fn(n)
    return {r["key"]: r["value"] for r in n.rows}


def test_hallmark_reported_reads_the_quoted_rows(tmp_path):
    cn = _load_script("collect_numbers")
    rows = []
    for ds, contrast, direction, pathway in cn.HALLMARK_REPORTED:
        rows.append([ds, contrast, direction, pathway, 21, 1e-8, "as_deposited"])
        # distractors: same pathway, other direction / other scenario
        grp = contrast.split("_vs_")[0]
        rows.append([ds, contrast, f"up_in_{grp}x", pathway, 99, 0.5, "as_deposited"])
        rows.append([ds, contrast, direction, pathway, 77, 0.9, "cd45_rotated"])
    rows[0][4:6] = [35, 1.22e-18]
    cols = ["dataset", "contrast", "direction", "pathway", "n_overlap", "p_adj_BH", "label_scenario"]
    _write(tmp_path, "pathway_enrichment_hallmark.csv", pd.DataFrame(rows, columns=cols))
    led = _ledger(cn, tmp_path, cn.hallmark_reported)
    key = "hallmark.Macrophage_sorted.ECM_vs_Saline.up_in_Saline.TNFA_SIGNALING_VIA_NFKB"
    assert led[f"{key}.n_genes"] == 35 and led[f"{key}.padj"] == pytest.approx(1.22e-18)
    emt = "hallmark.Fibroblast_sorted.PCL_vs_Saline.up_in_PCL.EPITHELIAL_MESENCHYMAL_TRANSITION"
    assert led[f"{emt}.n_genes"] == 21
    assert sum(k.startswith("hallmark.") for k in led) == 2 * len(cn.HALLMARK_REPORTED)


def test_pseudobulk_and_implant_universe_counts(tmp_path):
    cn = _load_script("collect_numbers")
    pb = pd.DataFrame(
        {
            "contrast": ["PCL_vs_Saline"] * 3 + ["ECM_vs_PCL"] * 2,
            "gene": ["a", "b", "c", "a", "b"],
            "padj": [0.01, 0.5, 0.99, 0.2, 0.9],
            "label_scenario": "as_deposited",
        }
    )
    _write(tmp_path, "robustness/pseudobulk_macrophage_GSE175889.csv", pb)
    imp = pd.DataFrame({"gene": list("abcd") + list("ab"), "label_scenario": ["as_deposited"] * 4 + ["x"] * 2})
    _write(tmp_path, "implant_vs_saline_macrophage.csv", imp)
    led = _ledger(cn, tmp_path, cn.pseudobulk, cn.implant_universe)
    assert led["pseudobulk.PCL_vs_Saline.n_genes_tested"] == 3
    assert led["pseudobulk.ECM_vs_PCL.n_genes_tested"] == 2
    assert led["implant.mac.n_genes_tested"] == 4


def _support(genes, extra: dict) -> pd.DataFrame:
    df = pd.DataFrame({"gene": genes, **extra})
    for src in ("Macrophage_sorted",):
        for rule in ("same_direction", "sig_same_direction"):
            df[f"{src}_{rule}"] = True
    return df


def test_severity_pseudobulk_padj_range_and_replicate_genes(tmp_path):
    cn = _load_script("collect_numbers")
    cfg = load_config(DEFAULT_CONFIG)
    rep = cfg["robustness"]["severity_replicate"]["name"]
    sup = _support(["g1", "g2", "g3"], {"pseudobulk_p_adj": [0.9999, 0.731, 0.9999]})
    _write(tmp_path, "robustness/macrophage_severity_gene_support.csv", sup)
    rep_sup = _support(
        ["Il1b", "Smpd3", "Rps28"],
        {
            f"{rep}_log2FC": [-0.006, 1.866, 1.048],
            f"{rep}_p_adj": [6.5e-10, 1e-42, 5e-140],
            "cell_type": ["Macrophage", "Fibroblast", "Fibroblast"],
        },
    )
    _write(tmp_path, f"robustness/severity_gene_support_{rep}.csv", rep_sup)
    led = _ledger(cn, tmp_path, lambda n: cn.severity_support(n, cfg))
    assert led["severity_support.pseudobulk.padj_max"] == pytest.approx(0.9999)
    assert led["severity_support.pseudobulk.padj_min"] == pytest.approx(0.731)
    assert led["severity_support.pseudobulk.padj_min_gene"] == "g2"
    assert led["severity_replicate.Macrophage.Il1b.log2FC"] == pytest.approx(-0.006)
    assert led["severity_replicate.Macrophage.Il1b.padj"] == pytest.approx(6.5e-10)
    assert led["severity_replicate.Fibroblast.Smpd3.log2FC"] == pytest.approx(1.866)
    assert led["severity_replicate.Fibroblast.Rps28.log2FC"] == pytest.approx(1.048)


def test_rotation_audit_records_every_contrast_rho(tmp_path):
    cn = _load_script("collect_numbers")
    rot = pd.DataFrame(
        {
            "reference_set": "Macrophage_sorted",
            "target_set": "CD45_old",
            "mapping_ref_to_target": ["rotated", "identity"],
            "is_identity": [False, True],
            "rho_PCL_vs_Saline": [0.47, -0.6],
            "rho_ECM_vs_Saline": [0.1356, -0.1356],
            "rho_ECM_vs_PCL": [0.41, 0.02],
            "mean_contrast_rho": [0.34, -0.27],
            "label_scenario": SCENARIO_INDEPENDENT,
        }
    )
    _write(tmp_path, "robustness/gse175889_contrast_rotation_audit.csv", rot)
    for rel, cols in (
        ("robustness/macrophage_library_pair_rho.csv", ["contrast", "dataset_a", "dataset_b", "spearman_rho"]),
        (
            "robustness/gse175889_label_permutation_audit.csv",
            ["target_set", "mapping_ref_to_target", "is_identity", "mean_spearman_rho"],
        ),
    ):
        _write(tmp_path, rel, pd.DataFrame(columns=cols))
    led = _ledger(cn, tmp_path, cn.discordance)
    assert led["audit_contrast.CD45_old.top.rho_ECM_vs_Saline"] == pytest.approx(0.1356)
    assert led["audit_contrast.CD45_old.identity.rho_ECM_vs_Saline"] == pytest.approx(-0.1356)
    assert led["audit_contrast.CD45_old.identity.mean_contrast_rho"] == pytest.approx(-0.27)


def _de(dataset, contrast, n_group, n_ref, scenarios=("as_deposited",)):
    return pd.DataFrame(
        [[dataset, "Macrophage", contrast, n_group, n_ref, g, sc] for sc in scenarios for g in ("a", "b")],
        columns=["dataset", "cell_type", "contrast", "n_cells_group", "n_cells_ref", "gene", "label_scenario"],
    )


def test_neutrophil_counts_and_tested_cell_range_skip_untested_populations(tmp_path):
    cn = _load_script("collect_numbers")
    cfg = load_config(DEFAULT_CONFIG)
    cc = pd.DataFrame(
        [
            ["Macrophage", "ECM", 84, "CD45_young"],
            ["Macrophage", "Saline", 762, "CD45_young"],
            ["Macrophage", "PCL", 3, "CD45_young"],  # annotated, never in a tested contrast
            ["Neutrophil", "Saline", 173, "CD45_young"],
            ["Neutrophil", "ECM", 1, "CD45_young"],
            ["Macrophage", "MechStim", 4647, "GSE227908"],
            ["Macrophage", "Control", 7380, "GSE203099"],  # annotation check only: never tested
        ],
        columns=["cell_type", "condition", "n_cells", "dataset"],
    ).assign(label_scenario="as_deposited")
    _write(tmp_path, "cell_counts_by_type_and_condition.csv", cc)
    # a non-primary scenario arm must not set the range
    de = _de("CD45_young", "ECM_vs_Saline", 84, 762, scenarios=("as_deposited", "strict"))
    de.loc[de["label_scenario"] == "strict", ["n_cells_group", "n_cells_ref"]] = [2, 9999]
    _write(tmp_path, "DE_all_genes_all_datasets.csv", de)
    _write(tmp_path, "meta/DE_GSE227908.csv", _de("GSE227908", "MechStim_vs_Standard", 4647, 1200))
    # a retired table left in meta/ (GSE203099 has no configured contrasts) is ignored
    _write(tmp_path, "meta/DE_GSE203099.csv", _de("GSE203099", "Control_vs_X", 7380, 4))
    led = _ledger(cn, tmp_path, lambda n: cn.cells(n, cfg), lambda n: cn.tested_cell_range(n, cfg))
    assert led["cells.CD45_young.Neutrophil.Saline"] == 173
    assert led["cells.CD45_young.Neutrophil.ECM"] == 1
    assert led["cells.tested.min"] == 84 and led["cells.tested.min_population"] == "CD45_young Macrophage ECM"
    assert led["cells.tested.max"] == 4647
    assert led["cells.tested.max_population"] == "GSE227908 Macrophage MechStim"


def test_neutrophil_keys_are_in_sorted_dataset_order(tmp_path):
    cn = _load_script("collect_numbers")
    cfg = load_config(DEFAULT_CONFIG)
    datasets = ["GSE227908", "CD45_young", "GSE203099"]
    cc = pd.DataFrame(
        [["Neutrophil", "A", 5, d] for d in datasets], columns=["cell_type", "condition", "n_cells", "dataset"]
    ).assign(label_scenario="as_deposited")
    _write(tmp_path, "cell_counts_by_type_and_condition.csv", cc)
    n = cn.Numbers(tmp_path, "as_deposited")
    cn.cells(n, cfg)
    keys = [r["key"] for r in n.rows if ".Neutrophil." in r["key"]]
    assert keys == sorted(keys) and len(keys) >= 2


def test_stale_circular_monocyte_filter_keys_are_gone():
    src = (ROOT / "scripts" / "collect_numbers.py").read_text()
    assert 'f"monocyte_filter.t' not in src
    assert "monocyte_filter_indep." in src


# ---------------------------------------------------------------- supplementary tables


def _results_fixture(out: Path) -> None:
    """Tiny pipeline outputs whose cells carry text a numeric round trip would change."""
    awkward = {"x": ["1.0000000000000002e-300", "0.1", "", "a,b"], "y": ["True", "NaN", "7", "-0.0"]}
    for t in _load_script("export_supplementary").TABLES:
        df = pd.DataFrame({"gene": ["g1", "g2", "g3", "g4"], **awkward})
        _write(out, t.source, df)


def test_export_supplementary_is_byte_identical_without_scenarios(tmp_path):
    es = _load_script("export_supplementary")
    res, dest = tmp_path / "res", tmp_path / "dest"
    _results_fixture(res)
    rows = es.export_all(res, dest, "as_deposited")
    for t in es.TABLES:
        assert (dest / t.filename).read_bytes() == (res / t.source).read_bytes(), t.number
        assert rows[t.number] == 4
    text = (dest / "README.md").read_text()
    assert all(t.filename in text and t.source in text for t in es.TABLES)


def test_export_supplementary_keeps_primary_rows_and_columns(tmp_path):
    es = _load_script("export_supplementary")
    res, dest = tmp_path / "res", tmp_path / "dest"
    df = pd.DataFrame(
        {
            "gene": ["a", "b", "c"],
            "v": ["1.5", "2", "3"],
            "label_scenario": ["as_deposited", SCENARIO_INDEPENDENT, "cd45_rotated"],
        }
    )
    for t in es.TABLES:
        _write(res, t.source, df)
    es.export_all(res, dest, "as_deposited")
    s1 = pd.read_csv(dest / "Table_S1_macrophage_severity_gene_support.csv", dtype=str)
    assert list(s1.columns) == ["gene", "v"] and list(s1["gene"]) == ["a", "b"]
    s6 = pd.read_csv(dest / "Table_S6_label_scenario_summary.csv", dtype=str)
    assert list(s6["label_scenario"]) == list(df["label_scenario"])


def test_export_supplementary_requires_core_sources_but_not_optional(tmp_path):
    es = _load_script("export_supplementary")
    res, dest = tmp_path / "res", tmp_path / "dest"
    _results_fixture(res)
    for t in es.TABLES:
        if t.optional:
            (res / t.source).unlink()
    rows = es.export_all(res, dest, "as_deposited")
    assert all(rows[t.number] is None for t in es.TABLES if t.optional)
    assert "Table S6" not in (dest / "README.md").read_text()
    (res / es.TABLES[0].source).unlink()
    with pytest.raises(FileNotFoundError, match="Table S1"):
        es.export_all(res, dest, "as_deposited")


# ---------------------------------------------------------------- release bundle


HEAD = "a" * 40


def _no_history(_commit):
    return None


@pytest.fixture
def release_inputs(tmp_path):
    """A results dir + supplementary dir written through the run manifest, with every REQUIRED output."""
    er = _load_script("export_release")
    from fbr_meta import run_manifest as rm

    res, supp = tmp_path / "results_v3", tmp_path / "supp"
    config = tmp_path / "config.yaml"
    config.write_text("seed: 0\n")
    res.mkdir()
    info = {
        "run_id": "r1",
        "completed": True,
        "finished_at": "t1",
        "git_commit": HEAD,
        "git_dirty": False,
        "config_sha256": er.sha256_file(config),
    }
    (res / "run_info.json").write_text(json.dumps(info))
    rm.start_manifest(res, "r1")
    for rel in er.REQUIRED["results"]:
        if rel == "run_info.json":
            continue
        if rel.endswith(".png"):
            (res / rel).parent.mkdir(parents=True, exist_ok=True)
            (res / rel).write_bytes(b"\x89PNG fake " + rel.encode())
        else:
            _write(res, rel, pd.DataFrame({"gene": ["a", "b"], "value": [1.5, -2.0], "src": rel}))
    _write(res, "robustness/doublet_summary.csv", pd.DataFrame({"x": [1]}))
    prov = {"inputs_pinned": True, "run_id": "r1", "config_sha256": info["config_sha256"]}
    (res / er.PROVENANCE_SUMMARY_JSON).write_text(json.dumps(prov))
    rm.record_outputs(res, res, "results", "run_all", 0)
    supp.mkdir()
    copies = {er.SUPP_LEDGER: er.LEDGER, er.S8: er.PROVENANCE_SUMMARY_CSV}
    for rel in er.REQUIRED["supplementary"]:
        (supp / rel).write_bytes((res / copies[rel]).read_bytes() if rel in copies else rel.encode())
    rm.record_outputs(res, supp, "supplementary", "export_supplementary", 0)
    # leftovers of earlier runs / retired analyses: present on disk but not in this run's manifest
    manifest = rm.load_manifest(res)
    (res / "meta" / "DE_GSE203099.csv").write_text("retired\n")
    (res / "cache.h5ad").write_bytes(b"not archived")
    (supp / "Table_S9_old.csv").write_text("old\n")
    rm.write_manifest(res, manifest)
    return er, res, config, supp, info


def _check(er, res, config, supp, status=(), since=_no_history, head=HEAD, repo=None):
    return er.check_release(res, config, supp, head, list(status), since, repo or res.parent)


def _set_info(res: Path, info: dict, **changes) -> None:
    (res / "run_info.json").write_text(json.dumps({**info, **changes}))


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"completed": False}, "not marked completed"),
        ({"git_dirty": True}, "dirty or unknown working tree"),
        ({"git_dirty": None}, "dirty or unknown working tree"),
        ({"git_commit": "b" * 40}, "is not HEAD"),
        ({"config_sha256": "0" * 64}, "config_sha256 mismatch"),
        ({"run_id": "other"}, "run_id"),
    ],
)
def test_release_refuses_bad_run_info(release_inputs, changes, message):
    er, res, config, supp, info = release_inputs
    _set_info(res, info, **changes)
    with pytest.raises(SystemExit, match=message):
        _check(er, res, config, supp)


def test_release_refuses_missing_changed_or_unrecorded_outputs(release_inputs):
    er, res, config, supp, _ = release_inputs
    (res / "figures" / "figure2_severity_axis.png").unlink()
    (res / "DE_fibroblast_6wk_all_genes.csv").write_text("edited\n")
    with pytest.raises(SystemExit) as exc:
        _check(er, res, config, supp)
    assert "missing: results/figures/figure2_severity_axis.png" in str(exc.value)
    assert "changed since run_all wrote it: results/DE_fibroblast_6wk_all_genes.csv" in str(exc.value)


def test_release_requires_every_declared_output(release_inputs):
    """A file that exists on disk but was not written by this run does not satisfy the inventory."""
    er, res, config, supp, _ = release_inputs
    from fbr_meta import run_manifest as rm

    manifest = rm.load_manifest(res)
    manifest["files"] = [e for e in manifest["files"] if e["path"] != "Table_S1_macrophage_severity_gene_support.csv"]
    rm.write_manifest(res, manifest)
    with pytest.raises(SystemExit, match="required output not written by this run: supplementary/Table_S1"):
        _check(er, res, config, supp)
    (res / "run_manifest.json").unlink()
    with pytest.raises(SystemExit, match="predate run manifests"):
        _check(er, res, config, supp)


def test_release_refuses_dirty_tree_and_stale_ledger(release_inputs):
    er, res, config, supp, _ = release_inputs
    with pytest.raises(SystemExit, match="uncommitted changes outside .*scripts/run_all.py"):
        _check(er, res, config, supp, status=["scripts/run_all.py"])
    (supp / er.SUPP_LEDGER).write_text("key,value\nold,0\n")
    with pytest.raises(SystemExit, match="export_supplementary"):
        _check(er, res, config, supp)
    (res / "run_info.json").unlink()
    with pytest.raises(SystemExit, match="run_all.py first"):
        _check(er, res, config, supp)


def test_release_dirty_check_exempts_only_this_runs_output_files(release_inputs):
    er, res, config, supp, _ = release_inputs
    ok = [
        "results_v3/run_info.json",
        "results_v3/run_manifest.json",
        "results_v3/figures/figure1_material_programs.png",
        "supp/Table_S5_numbers_for_manuscript.csv",
    ]
    _check(er, res, config, supp, status=ok)
    # same directories, but files this run did not write: not exempt
    for path in ["results_v3/figures/notes.py", "results_v3/meta/DE_GSE203099.csv", "supp/Table_S9_old.csv"]:
        with pytest.raises(SystemExit, match="uncommitted changes outside"):
            _check(er, res, config, supp, status=[*ok, path])


def test_porcelain_parser_reports_both_sides_of_renames():
    er = _load_script("export_release")
    out = "\0".join(
        [
            " M results_v3/run_info.json",
            "R  results_v3/figures/figure1_material_programs.png",
            "scripts/run_all.py",
            "?? a b.txt",
            "C  x/copy.py",
            "x/orig.py",
            "",
        ]
    )
    assert er.parse_porcelain_z(out) == [
        "results_v3/run_info.json",
        "results_v3/figures/figure1_material_programs.png",
        "scripts/run_all.py",
        "a b.txt",
        "x/copy.py",
        "x/orig.py",
    ]


def test_release_accepts_ancestor_run_commit_only_if_later_commits_touch_outputs(release_inputs):
    er, res, config, supp, info = release_inputs
    head = "c" * 40
    outputs = ["results_v3/run_info.json", "results_v3/numbers_for_manuscript.csv", "supp/README.md"]
    _check(er, res, config, supp, head=head, since=lambda c: outputs if c == HEAD else None)
    with pytest.raises(SystemExit, match="not outputs of this run: scripts/run_all.py"):
        _check(er, res, config, supp, head=head, since=lambda c: [*outputs, "scripts/run_all.py"])
    with pytest.raises(SystemExit, match="not outputs of this run: results_v3/figures/extra.png"):
        _check(er, res, config, supp, head=head, since=lambda c: ["results_v3/figures/extra.png"])
    with pytest.raises(SystemExit, match="is not HEAD .* or an ancestor"):
        _check(er, res, config, supp, head=head, since=_no_history)


def test_release_bundle_contents_and_manifest_verify(release_inputs, tmp_path):
    import gzip

    er, res, config, supp, info = release_inputs
    got_info, entries, stale = _check(er, res, config, supp)
    assert got_info == info
    assert stale == ["results/cache.h5ad", "results/meta/DE_GSE203099.csv", "supplementary/Table_S9_old.csv"]
    dest = tmp_path / "release"
    dest.mkdir()
    rel_info = {"run_commit": HEAD, "release_commit": HEAD, "stale_not_archived": stale}
    manifest = er.build_bundle(entries, res, supp, config, dest, "fbr-meta-test", rel_info)
    bundle = dest / "fbr-meta-test"
    listed = {line.split("  ", 1)[1] for line in manifest.read_text().splitlines()}
    expected = {"config.yaml", "release_info.json", "results_v3/run_manifest.json"}
    expected |= {er.bundle_path(e) for e in entries}
    assert listed == expected
    assert "results_v3/meta/DE_GSE203099.csv.gz" not in listed and "results_v3/cache.h5ad" not in listed
    assert "results_v3/robustness/doublet_summary.csv.gz" in listed
    assert "results_v3/numbers_for_manuscript.csv" in listed and "results_v3/run_info.json" in listed
    assert all(f"results_v3/{r}" in listed or f"results_v3/{r}.gz" in listed for r in er.REQUIRED["results"])
    assert all(f"supplementary_tables/{r}" in listed for r in er.REQUIRED["supplementary"])
    de = bundle / "results_v3" / "DE_all_genes_all_datasets.csv.gz"
    assert gzip.decompress(de.read_bytes()) == (res / "DE_all_genes_all_datasets.csv").read_bytes()
    assert json.loads((bundle / "release_info.json").read_text())["run_commit"] == HEAD
    assert er.verify_manifest(bundle) == []
    # deterministic: rebuilding gives the same checksums
    first = manifest.read_text()
    er.build_bundle(entries, res, supp, config, dest, "fbr-meta-test", rel_info, force=True)
    assert manifest.read_text() == first
    # tampering, deletion and stray files are all reported
    (bundle / "config.yaml").write_text("seed: 1\n")
    (bundle / "results_v3" / "run_info.json").unlink()
    (bundle / "extra.txt").write_text("x")
    assert er.verify_manifest(bundle) == ["config.yaml", "extra.txt", "results_v3/run_info.json"]
    with pytest.raises(SystemExit, match="already exists"):
        er.build_bundle(entries, res, supp, config, dest, "fbr-meta-test", rel_info)


@pytest.mark.parametrize("label", ["../x", "..", "a/b", "", ".hidden", "v1 0", "a..b"])
def test_release_label_must_be_a_single_safe_segment(label):
    er = _load_script("export_release")
    with pytest.raises(SystemExit, match="release label"):
        er.release_name("f" * 40, label)


def test_release_force_never_deletes_outside_dest(release_inputs, tmp_path):
    er, res, config, supp, _ = release_inputs
    _, entries, _ = _check(er, res, config, supp)
    dest = tmp_path / "release"
    dest.mkdir()
    victim = tmp_path / "victim"
    victim.mkdir()
    (victim / "keep.txt").write_text("keep")
    with pytest.raises(SystemExit, match="not directly inside"):
        er.build_bundle(entries, res, supp, config, dest, "../victim", {}, force=True)
    assert (victim / "keep.txt").read_text() == "keep"
    assert er.release_name("f" * 40, "v1.0.0") == "fbr-meta-v1.0.0"
    assert er.release_name("f" * 40, None, repo=tmp_path) == "fbr-meta-" + "f" * 12


# ---------------------------------------------------------------- manuscript export


def test_newest_draft_sorts_numerically(tmp_path):
    em = _load_script("export_manuscript")
    for n in (3, 9, 10):
        (tmp_path / f"FBR_Meta_Analysis_bioRxiv_Draft{n}.md").write_text("# x\n")
    (tmp_path / "FBR_Meta_Analysis_bioRxiv_DraftNotes.md").write_text("ignored\n")
    assert em.newest_draft(tmp_path).name == "FBR_Meta_Analysis_bioRxiv_Draft10.md"
    with pytest.raises(FileNotFoundError, match="pass --input"):
        em.newest_draft(tmp_path / "empty")


def test_find_chrome_order_and_error(tmp_path, monkeypatch):
    em = _load_script("export_manuscript")
    exe = tmp_path / "my-chrome"
    exe.write_text("#!/bin/sh\n")
    exe.chmod(0o755)
    assert em.find_chrome(str(exe)) == str(exe)
    with pytest.raises(FileNotFoundError, match="--chrome"):
        em.find_chrome(str(tmp_path / "missing"))
    monkeypatch.setattr(em.shutil, "which", lambda name: "/usr/bin/chromium" if name == "chromium" else None)
    assert em.find_chrome() == "/usr/bin/chromium"
    monkeypatch.setattr(em.shutil, "which", lambda name: None)
    monkeypatch.setattr(em, "MACOS_CHROME", tmp_path / "absent")
    with pytest.raises(FileNotFoundError, match="pass --chrome"):
        em.find_chrome()


def test_unconverted_math_raises(tmp_path):
    em = _load_script("export_manuscript")
    with pytest.raises(ValueError, match="Unconverted LaTeX"):
        em.markdown_to_html("costs $5", tmp_path)


# ---------------------------------------------------------------- input checksums


def test_checksum_manifest_round_trip(tmp_path, monkeypatch):
    ci = _load_script("checksum_inputs")
    monkeypatch.chdir(tmp_path)
    cfg = {"gene_sets": {"hallmark": "data/gene_sets/h.gmt", "hcop_mouse": "data/gene_sets/hcop.txt.gz"}}
    data, gse = Path("data"), Path("data/GSE175889_RAW")
    assert ci.key_to_path("hallmark_gmt", cfg, data, gse) == Path("data/gene_sets/h.gmt")
    assert ci.key_to_path("GSE175889/GSM1_x.csv.gz", cfg, data, gse) == gse / "GSM1_x.csv.gz"
    assert ci.key_to_path("GSE227908/GSE227908_RAW.tar", cfg, data, gse) == data / "GSE227908_RAW.tar"
    gse.mkdir(parents=True)
    (gse / "GSM1_x.csv.gz").write_bytes(b"counts")
    sha = _load_script("export_release").sha256_file
    manifest = tmp_path / "SHA256SUMS"
    manifest.write_text(ci.manifest_text({gse / "GSM1_x.csv.gz": sha(gse / "GSM1_x.csv.gz"), data / "gone": "0" * 64}))
    assert ci.check(manifest, sha) == ["missing: data/gone"]
    (gse / "GSM1_x.csv.gz").write_bytes(b"changed")
    assert "checksum mismatch: data/GSE175889_RAW/GSM1_x.csv.gz" in ci.check(manifest, sha)


def test_git_helpers_on_a_real_repository(tmp_path):
    import subprocess

    er = _load_script("export_release")

    def git(*args):
        subprocess.run(
            ["git", "-C", str(tmp_path), "-c", "user.name=t", "-c", "user.email=t@example.org", *args],
            check=True,
            capture_output=True,
        )

    git("init", "-q")
    (tmp_path / "README.md").write_text("a\n")
    (tmp_path / "results_v3").mkdir()
    (tmp_path / "results_v3" / "run_info.json").write_text("{}\n")
    git("add", ".")
    git("commit", "-qm", "init")
    run_commit = er.git("rev-parse", "HEAD", repo=tmp_path)
    (tmp_path / "results_v3" / "run_info.json").write_text('{"completed": true}\n')
    (tmp_path / "README.md").write_text("b\n")  # leading space in porcelain: " M README.md"
    assert sorted(er.status_paths(tmp_path)) == ["README.md", "results_v3/run_info.json"]
    git("commit", "-qam", "outputs")
    assert sorted(er.changed_since(run_commit, tmp_path)) == ["README.md", "results_v3/run_info.json"]
    assert er.changed_since("0" * 40, tmp_path) is None and er.changed_since(None, tmp_path) is None


def test_release_refuses_stale_s8_and_unpinned_or_foreign_provenance(release_inputs):
    """S8 must be the current provenance summary; an unpinned audit, or one of another run/config, never ships."""
    er, res, config, supp, _ = release_inputs
    _check(er, res, config, supp)
    (supp / er.S8).write_text("key,value\nold,0\n")
    with pytest.raises(SystemExit, match="is not the current provenance/provenance_summary.csv"):
        _check(er, res, config, supp)
    (supp / er.S8).write_bytes((res / er.PROVENANCE_SUMMARY_CSV).read_bytes())
    summary = res / er.PROVENANCE_SUMMARY_JSON
    good = json.loads(summary.read_text())
    for edit, msg in (
        ({"inputs_pinned": False}, "unpinned inputs"),
        ({"run_id": "r0"}, "annotates another run_all run"),
        ({"config_sha256": "0" * 64}, "different config"),
    ):
        summary.write_text(json.dumps({**good, **edit}))
        with pytest.raises(SystemExit, match=msg):
            _check(er, res, config, supp)
