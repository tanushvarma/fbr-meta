---
status: accepted
---

# Private Numba Cache Per Run

`run_all.py --with-decoupler` segfaulted every time at the contamination sensitivity stage for `Macrophage_sorted`. scanpy and decoupler both compile kernels with `numba.njit(cache=True)`, so by default their machine code is loaded from `__pycache__` in site-packages, compiled by other processes on other days. Once `decoupler` is imported, scanpy's cached float64 `rankdata` kernel runs a clashing argsort helper and indexes with garbage. `contaminant_source_bound` was simply the first caller to pass float64. The crash is order-dependent: the kernel is fine without decoupler, fine if it was loaded before decoupler, and fine for float32. It does not depend on the data or the threading layer. A wrong-but-not-crashing kernel would have produced silently wrong Wilcoxon p-values.

The pipeline entry points that reach Numba (`run_all.py`, and `run_provenance.py` through scanpy's QC and annotation in `gate_cells`) call `fbr_meta.numba_cache.use_private_numba_cache()` before anything imports numba. It sets `NUMBA_CACHE_DIR` to a new empty temp directory, so every kernel compiles fresh within the run's process tree. It then imports numba and asks numba's own cache locator where a `cache=True` kernel would go: numba silently skips an unwritable `NUMBA_CACHE_DIR` and falls back to `__pycache__` in site-packages, so the helper aborts unless the locator resolves into the private directory, and `run_info.json` records `private: true` only after that check. Child processes (subprocess, joblib/loky workers) inherit the directory, and it is deleted at exit by the process that created it only (a forked child running atexit handlers leaves it alone). The helper raises if numba is already imported, because setting the variable then would do nothing. An inherited `NUMBA_CACHE_DIR` is replaced with a warning rather than reused, since a shared cache brings the bug back. Importing the module has no side effects and does not import numba.

As a second guard, `run_all.py` checks scanpy's Wilcoxon test before writing any output, after importing decoupler when `--with-decoupler` is set. The check (`fbr_meta.selfcheck`) runs the public `rank_genes_groups` API on a small fixed-seed array with ties and zeros, in float32 and float64, dense and CSR. It compares scores and p-values with an independent `scipy.stats` reference and aborts on a mismatch. `run_info.json` records both (`numba_cache`, `wilcoxon_self_check`).

## Considered Options

- Switching the Numba threading layer (`NUMBA_THREADING_LAYER=omp`): rejected, the crash reproduces with it.
- Warming scanpy's kernels before importing decoupler: rejected, it works only because of import order, which any refactor can silently break.
- Deleting site-packages `__pycache__`: rejected, the caches come back on the next run of any process that uses those packages.
- Pinning other scanpy or decoupler versions: not pursued. The fault is reusing caches across processes rather than a known bad release, and the decoupler pin is set by ADR-0006.

## Consequences

- Each run recompiles its Numba kernels: about a minute for `import decoupler`, plus scanpy's kernels on first use. A crashed run (e.g. SIGKILL) leaves its temp directory behind; atexit does not run.
- Library users importing `fbr_meta` are unaffected; only the entry scripts change the Numba cache.
- The self-check guards DE correctness only for the kernels scanpy's Wilcoxon test uses. Other cached kernels are protected by the private cache alone.
