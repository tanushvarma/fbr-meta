"""Row order of severity-gene outputs must not depend on ``PYTHONHASHSEED`` (issue #8).

``run_all.py`` used to build the severity-gene -> direction map by iterating Python sets, so the order of genes in
``robustness/contaminant_source_per_gene.csv`` / ``contaminant_source_tipping.csv`` and of the
``qc.contaminant_source.*`` ledger keys followed string hashing. These tests run the real helper and the real
smoke pipeline in subprocesses under two hash seeds and require identical bytes and key order."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
HASH_SEEDS = ("1", "2")
CONTAMINANT_CSVS = ("robustness/contaminant_source_per_gene.csv", "robustness/contaminant_source_tipping.csv")

# Put src/ first on sys.path without PYTHONPATH, which breaks on checkout paths that contain ":".
LAUNCH = (
    "import runpy, sys; sys.path.insert(0, sys.argv.pop(1)); sys.argv.pop(0); "
    "runpy.run_path(sys.argv[0], run_name='__main__')"
)

HELPER_PROBE = """
import json, sys
sys.path.insert(0, sys.argv[1])
import pandas as pd
from fbr_meta.core import severity_directions

up = [f"Up{c}{i}" for c in "QWERTYUIOP" for i in range(3)]
dn = [f"Dn{c}{i}" for c in "ASDFGHJKL" for i in range(3)]
sev_mac = pd.DataFrame({
    "gene": up + dn + ["Neither"],
    "n_studies_up": [2] * len(up) + [0] * len(dn) + [1],
    "n_studies_down": [0] * len(up) + [2] * len(dn) + [1],
})
dirs = severity_directions(
    set(sev_mac.loc[sev_mac["n_studies_up"] == 2, "gene"]), set(sev_mac.loc[sev_mac["n_studies_down"] == 2, "gene"])
)
print(json.dumps(list(dirs.items())))
"""

LEDGER_NO_PROVENANCE = """
import importlib.util, sys
src, scripts, config, out = sys.argv[1:5]
sys.path.insert(0, src)
spec = importlib.util.spec_from_file_location("collect_numbers", f"{scripts}/collect_numbers.py")
cn = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cn)
cn.provenance = lambda n: None
sys.argv = ["collect_numbers.py", "--config", config, "--out", out]
cn.main()
"""


def _env(seed: str, cwd: Path) -> dict[str, str]:
    return {**os.environ, "PYTHONHASHSEED": seed, "MPLCONFIGDIR": str(cwd / ".mplcache")}


def _run(script: str, *args: str, cwd: Path, seed: str) -> None:
    cmd = [sys.executable, "-c", LAUNCH, str(ROOT / "src"), str(ROOT / "scripts" / script), *args]
    proc = subprocess.run(cmd, cwd=cwd, env=_env(seed, cwd), capture_output=True, text=True)
    assert proc.returncode == 0, f"{script} failed:\n{proc.stdout[-3000:]}\n{proc.stderr[-6000:]}"


def test_severity_directions_order_and_values_are_hash_seed_independent(tmp_path):
    outs = []
    for seed in HASH_SEEDS:
        proc = subprocess.run(
            [sys.executable, "-c", HELPER_PROBE, str(ROOT / "src")],
            env=_env(seed, tmp_path),
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 0, proc.stderr[-3000:]
        outs.append(proc.stdout)
    assert outs[0] == outs[1]

    items = json.loads(outs[0])
    up = sorted(g for g, d in items if d == 1)
    dn = sorted(g for g, d in items if d == -1)
    assert items == [[g, 1] for g in up] + [[g, -1] for g in dn]
    assert len(up) == 30 and len(dn) == 27 and "Neither" not in dict(items)


def test_severity_directions_down_wins_on_overlap_as_before():
    from fbr_meta.core import severity_directions

    assert severity_directions({"B", "A", "C"}, {"C", "D"}) == {"A": 1, "B": 1, "C": -1, "D": -1}
    assert list(severity_directions({"B", "A", "C"}, {"C", "D"})) == ["A", "B", "C", "D"]
    assert severity_directions(set(), set()) == {}


@pytest.mark.smoke
def test_contaminant_source_outputs_and_ledger_are_hash_seed_independent(tmp_path):
    pytest.importorskip("pydeseq2")
    sys.path.insert(0, str(ROOT / "tests"))
    from smoke_fixtures import SEV_DOWN, SEV_UP, write_inputs

    assert len(SEV_UP) >= 3 and len(SEV_DOWN) >= 3  # several genes per direction, or order cannot vary
    config = write_inputs(tmp_path)
    files, ledgers = {}, {}
    for seed in HASH_SEEDS:
        out = tmp_path / f"out_seed{seed}"
        _run("run_all.py", "--config", str(config), "--out", str(out), cwd=tmp_path, seed=seed)
        # The real collect_numbers main() with only the Provenance Audit keys switched off (no audit run here).
        args = [str(ROOT / "src"), str(ROOT / "scripts"), str(config), str(out)]
        proc = subprocess.run(
            [sys.executable, "-c", LEDGER_NO_PROVENANCE, *args],
            cwd=tmp_path,
            env=_env(seed, tmp_path),
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 0, proc.stderr[-6000:]
        files[seed] = {rel: (out / rel).read_bytes() for rel in CONTAMINANT_CSVS}
        ledger = pd.read_csv(out / "numbers_for_manuscript.csv", dtype=str, keep_default_na=False)
        ledgers[seed] = ledger[ledger["key"].str.startswith("qc.contaminant_source.")].reset_index(drop=True)

    per_gene = pd.read_csv(tmp_path / f"out_seed{HASH_SEEDS[0]}" / CONTAMINANT_CSVS[0])
    seen = per_gene.drop_duplicates(["dataset", "gene"])
    for ds, g in seen.groupby("dataset"):
        assert g["gene"].isin(SEV_UP).sum() >= 3, ds
        assert g["gene"].isin(SEV_DOWN).sum() >= 3, ds
    for rel in CONTAMINANT_CSVS:
        assert files[HASH_SEEDS[0]][rel] == files[HASH_SEEDS[1]][rel], rel
    a, b = ledgers[HASH_SEEDS[0]], ledgers[HASH_SEEDS[1]]
    assert len(a) > 0 and a["key"].str.contains(r"\.tipping_fraction$").sum() >= 6
    assert a.equals(b)


# tested_cell_range on many arms tied on (n_cells, dataset, cell_type, condition): 24 tables t00..t23, plus a.csv and
# z.csv each read under 20 Label Scenarios s00..s19, so only field 5 (rel) and then field 6 (scenario) decide the
# extremes. The expected min is (a.csv, s00) and the max (z.csv, s19); a key on the first 4 or 5 fields picks in set
# iteration order and fails under fixed hash seeds. Prints [source_file, label_scenario] of the min and max rows.
TIE_PROBE = """
import json, sys
src, scripts = sys.argv[1:3]
sys.path.insert(0, src)
import importlib.util
import pandas as pd
spec = importlib.util.spec_from_file_location("collect_numbers", f"{scripts}/collect_numbers.py")
cn = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cn)

de = pd.DataFrame({
    "dataset": ["DS", "DS"], "cell_type": ["Macrophage", "Macrophage"], "contrast": ["A_vs_B", "C_vs_D"],
    "n_cells_group": [5, 50], "n_cells_ref": [20, 30],
})
scens = [f"s{i:02d}" for i in range(20)]
reads = [(f"t{i:02d}.csv", "s10") for i in range(24)]
reads += [("a.csv", s) for s in reversed(scens)] + [("z.csv", s) for s in scens]
queue = iter(reads)
cn.de_tables = lambda _n, _cfg: [rel for rel, _ in reads]
n = cn.Numbers(None, primary="s00")
n.read = lambda rel, scenario=None: de.assign(label_scenario=dict([next(queue)])[rel])
n.scen = lambda rows: str(rows["label_scenario"].iloc[0])
cn.tested_cell_range(n, {})
rows = {r["key"].split(".")[2]: r for r in n.rows}
print(json.dumps({k: [r["value"], r["source_file"], r["label_scenario"]] for k, r in rows.items()}))
"""


def tie_probe(scripts: Path, seed: str, cwd: Path) -> dict:

    proc = subprocess.run(
        [sys.executable, "-c", TIE_PROBE, str(ROOT / "src"), str(scripts)],
        cwd=cwd,
        env=_env(seed, cwd),
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr[-3000:]
    return json.loads(proc.stdout)


def test_tested_cell_range_breaks_ties_on_every_arm_field_under_any_hash_seed(tmp_path):
    """The min/max contrast arm is the lexicographic extreme over all six fields, whatever PYTHONHASHSEED is."""
    for seed in HASH_SEEDS:
        got = tie_probe(ROOT / "scripts", seed, tmp_path)
        assert got == {
            "min": [5, "a.csv", "s00"],
            "min_population": ["DS Macrophage A", "a.csv", "s00"],
            "max": [50, "z.csv", "s19"],
            "max_population": ["DS Macrophage C", "z.csv", "s19"],
        }, seed
