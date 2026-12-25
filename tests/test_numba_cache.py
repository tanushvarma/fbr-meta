"""Private per-run Numba cache and the Wilcoxon startup self-check (ADR-0013)."""

from __future__ import annotations

import importlib.util
import json
import os
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]

# The helper must act before numba is imported, so its behaviour is tested in fresh interpreters. src/ goes on
# sys.path explicitly: PYTHONPATH breaks on checkout paths that contain ":".
CHILD = r"""
import json, os, subprocess, sys, warnings
sys.path.insert(0, sys.argv[1])
from fbr_meta.numba_cache import ENV_VAR, use_private_numba_cache

assert "numba" not in sys.modules, "importing the helper imported numba"
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    cache = use_private_numba_cache()
fresh = sorted(str(p) for p in cache.path.rglob("*") if p.is_file())  # the locator check may add empty dirs

import numba
from numba import njit


@njit(cache=True)
def add_one(x):
    return x + 1


def worker_env(_):
    import numba

    return os.environ.get(ENV_VAR), numba.config.CACHE_DIR


add_one(1)
import numpy as np

try:
    from scanpy.tools._rank_genes_groups import rankdata  # one of the scanpy kernels behind the original crash
except ImportError:  # a scanpy release without this private kernel
    rankdata = None
if rankdata is not None:
    rankdata(np.array([[1.0, 0.0], [0.0, 0.0], [2.0, 1.0]]))
written = sorted(str(p.relative_to(cache.path)) for p in cache.path.rglob("*") if p.is_file())

child = subprocess.run(
    [sys.executable, "-c", "import os, numba; print(os.environ['NUMBA_CACHE_DIR']); print(numba.config.CACHE_DIR)"],
    capture_output=True, text=True, check=True,
).stdout.splitlines()  # paths may contain spaces

from joblib import Parallel, delayed

loky = Parallel(n_jobs=2, backend="loky")(delayed(worker_env)(i) for i in range(2))

print(json.dumps({
    "path": str(cache.path), "env": os.environ[ENV_VAR], "numba_dir": numba.config.CACHE_DIR, "fresh": fresh,
    "written": written, "child": child, "loky": loky, "record": cache.record(),
    "warnings": [str(w.message) for w in caught], "has_rankdata": rankdata is not None,
}))
"""


def _child(tmp_path: Path, env_extra: dict[str, str] | None = None) -> dict:
    script = tmp_path / "child.py"  # a file, so the cache=True function in it can be cached
    script.write_text(CHILD)
    env = {k: v for k, v in os.environ.items() if k != "NUMBA_CACHE_DIR"} | (env_extra or {})
    proc = subprocess.run(
        [sys.executable, str(script), str(ROOT / "src")], capture_output=True, text=True, env=env, cwd=tmp_path
    )
    assert proc.returncode == 0, proc.stderr[-4000:]
    return json.loads(proc.stdout.strip().splitlines()[-1])


def test_private_cache_is_fresh_used_inherited_and_removed(tmp_path):
    r = _child(tmp_path)
    path = r["path"]
    assert r["fresh"] == []  # a new empty directory
    assert r["env"] == path and Path(r["numba_dir"]) == Path(path)  # numba read it at import
    assert any("add_one" in f and f.endswith(".nbi") for f in r["written"]), r["written"]
    if r["has_rankdata"]:  # scanpy's kernel compiles into the private dir too
        assert any("rankdata" in f and f.endswith(".nbi") for f in r["written"]), r["written"]
    assert r["child"] == [path, path]  # a subprocess inherits it
    assert r["loky"] == [[path, path], [path, path]]  # and so do joblib/loky workers
    assert r["record"] == {"private": True, "replaced_inherited_cache_dir": False}
    assert r["warnings"] == []
    assert not Path(path).exists()  # removed at exit


def test_inherited_cache_dir_is_replaced_loudly_not_reused(tmp_path):
    shared = tmp_path / "shared_cache"
    shared.mkdir()
    r = _child(tmp_path, {"NUMBA_CACHE_DIR": str(shared)})
    assert Path(r["path"]) != shared and Path(r["numba_dir"]) == Path(r["path"])
    assert r["record"]["replaced_inherited_cache_dir"] is True
    assert any("Ignoring inherited NUMBA_CACHE_DIR" in w for w in r["warnings"])
    assert list(shared.iterdir()) == []  # nothing compiled into the shared cache
    assert shared.exists()  # and it is not deleted: it is not ours


def test_importing_the_helper_has_no_side_effects(tmp_path):
    code = (
        "import os, sys; sys.path.insert(0, sys.argv[1]); before = dict(os.environ); "
        "import fbr_meta.numba_cache; print('numba' in sys.modules, dict(os.environ) == before)"
    )
    out = subprocess.run([sys.executable, "-c", code, str(ROOT / "src")], capture_output=True, text=True, check=True)
    assert out.stdout.split() == ["False", "True"]


def test_aborts_when_numba_would_fall_back_from_an_unwritable_private_dir(tmp_path):
    """numba skips an unwritable NUMBA_CACHE_DIR silently and caches in site-packages; the helper must refuse."""
    if hasattr(os, "geteuid") and os.geteuid() == 0:
        pytest.skip("root can write to a read-only directory")
    locked = tmp_path / "locked"
    locked.mkdir()
    locked.chmod(0o500)
    code = (
        "import sys, tempfile; sys.path.insert(0, sys.argv[1]); "
        "from fbr_meta import numba_cache as nc; nc.tempfile.mkdtemp = lambda prefix: sys.argv[2]\n"
        "try:\n    nc.use_private_numba_cache()\nexcept nc.PrivateNumbaCacheNotUsedError as e:\n    print('ABORT', e)\n"
        "else:\n    print('RECORDED')"
    )
    env = {k: v for k, v in os.environ.items() if k != "NUMBA_CACHE_DIR"}
    try:
        out = subprocess.run(
            [sys.executable, "-c", code, str(ROOT / "src"), str(locked)], capture_output=True, text=True, env=env
        )
    finally:
        if locked.exists():  # the helper's own atexit cleanup may already have removed it
            locked.chmod(0o700)
    assert out.returncode == 0, out.stderr[-3000:]
    assert out.stdout.startswith("ABORT") and "not the private Numba cache" in out.stdout, out.stdout


def test_remove_only_runs_in_the_creating_process(tmp_path):
    from fbr_meta.numba_cache import _remove

    cache = tmp_path / "cache"
    cache.mkdir()
    _remove(cache, os.getpid() + 1)  # a forked child's atexit: leaves it alone
    assert cache.exists()
    _remove(cache, os.getpid())
    assert not cache.exists()


def test_raises_if_numba_is_already_imported(monkeypatch):
    pytest.importorskip("numba")
    from fbr_meta.numba_cache import NumbaAlreadyImportedError, use_private_numba_cache

    monkeypatch.delenv("NUMBA_CACHE_DIR", raising=False)
    with pytest.raises(NumbaAlreadyImportedError, match="already imported"):
        use_private_numba_cache()
    assert "NUMBA_CACHE_DIR" not in os.environ


# ---------------------------------------------------------------- Wilcoxon self-check


def test_self_check_passes_and_leaves_rng_state_alone():
    from fbr_meta.selfcheck import wilcoxon_self_check

    np_state, py_state = np.random.get_state(), random.getstate()
    result = wilcoxon_self_check()
    assert result["passed"] is True
    assert result["cases"] == ["float32/dense", "float32/csr", "float64/dense", "float64/csr"]
    after = np.random.get_state()
    assert after[0] == np_state[0] and np.array_equal(after[1], np_state[1]) and after[2:] == np_state[2:]
    assert random.getstate() == py_state


def test_self_check_reference_matches_scipy_mannwhitneyu_statistic():
    """The reference z is built from scipy ranks; its p must equal scipy's own Mann-Whitney U test."""
    from scipy import stats

    from fbr_meta.selfcheck import N_GROUP, check_values, scipy_reference

    x = check_values()
    z, p = scipy_reference(x, N_GROUP)
    assert np.allclose(2 * stats.norm.sf(np.abs(z)), p, rtol=1e-10)
    assert (p < 1e-6).any() and (p > 0.05).any()  # both strongly significant and null genes are checked
    ties = [len(np.unique(x[:, j])) < x.shape[0] for j in range(x.shape[1])]
    assert all(ties) and (x == 0).any()


@pytest.mark.parametrize("corrupt_dtype", [np.float32, np.float64])
def test_self_check_rejects_corrupted_ranks(monkeypatch, corrupt_dtype):
    from scanpy.tools import _rank_genes_groups as rgg

    from fbr_meta.selfcheck import WilcoxonSelfCheckError, wilcoxon_self_check

    real = rgg.rankdata

    def corrupted(data):
        ranks = real(data)
        if data.dtype == corrupt_dtype:  # a bad kernel for one dtype only, as in the original crash
            ranks = ranks[np.roll(np.arange(len(ranks)), 7)]
        return ranks

    monkeypatch.setattr(rgg, "rankdata", corrupted)
    with pytest.raises(WilcoxonSelfCheckError, match=np.dtype(corrupt_dtype).name):
        wilcoxon_self_check()


def test_self_check_rejects_a_silent_float64_to_float32_downcast(monkeypatch):
    """Ranking float64 input as float32 collapses the near-tie gene into ties; the float64 cases must fail."""
    from scanpy.tools import _rank_genes_groups as rgg

    from fbr_meta.selfcheck import WilcoxonSelfCheckError, wilcoxon_self_check

    real = rgg.rankdata
    monkeypatch.setattr(rgg, "rankdata", lambda data: real(np.asarray(data, dtype=np.float32)))
    with pytest.raises(WilcoxonSelfCheckError, match="float64"):
        wilcoxon_self_check()


def test_self_check_reports_nan_mismatches():
    from fbr_meta.selfcheck import _describe

    ref = np.array([1.0, 2.0, 3.0])
    got = np.array([np.nan, 2.0, 3.5])
    text = _describe(got, ref, ~np.isclose(got, ref), "score")
    assert "2 of 3 scores differ" in text and "1 NaN where scipy is finite" in text and "max |diff| 0.5" in text


def _load_run_all():
    spec = importlib.util.spec_from_file_location("run_all", ROOT / "scripts" / "run_all.py")
    run_all = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(run_all)
    return run_all


def test_run_all_imports_decoupler_before_the_self_check(monkeypatch):
    """With --with-decoupler the check must run with decoupler loaded (the crash needs it); no network, no import."""
    run_all = _load_run_all()
    calls = []
    real_import = run_all.importlib.import_module

    def fake_import(name, *a, **k):
        if name == "decoupler":
            calls.append("import decoupler")
            return object()
        return real_import(name, *a, **k)

    monkeypatch.setattr(run_all.importlib, "import_module", fake_import)
    monkeypatch.setattr(
        run_all, "wilcoxon_self_check", lambda: calls.append("check") or {"passed": True, "cases": ["fake"]}
    )
    run_all.startup_self_check(with_decoupler=True)
    assert calls == ["import decoupler", "check"]
    calls.clear()
    run_all.startup_self_check(with_decoupler=False)
    assert calls == ["check"]


def test_run_all_aborts_on_a_failed_self_check(monkeypatch):
    from scanpy.tools import _rank_genes_groups as rgg

    spec = importlib.util.spec_from_file_location("run_all", ROOT / "scripts" / "run_all.py")
    run_all = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(run_all)
    real = rgg.rankdata
    monkeypatch.setattr(rgg, "rankdata", lambda data: real(data)[::-1])
    with pytest.raises(SystemExit, match="Startup self-check failed"):
        run_all.startup_self_check(with_decoupler=False)
