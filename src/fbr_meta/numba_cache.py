"""A private, per-run Numba cache for the pipeline entry points (ADR-0013).

scanpy and decoupler compile kernels with ``numba.njit(cache=True)`` and, by default, load the machine code from
``__pycache__`` in site-packages, written by other processes on other days. After ``import decoupler`` such a cached
scanpy rank kernel can run a clashing helper and read garbage (a segfault, or silently wrong ranks). Pointing
``NUMBA_CACHE_DIR`` at a new empty directory for the run makes every kernel compile fresh in this process tree.

Importing this module has no side effects and does not import numba; only :func:`use_private_numba_cache` acts.
"""

from __future__ import annotations

import atexit
import os
import shutil
import sys
import tempfile
import warnings
from dataclasses import dataclass
from pathlib import Path

ENV_VAR = "NUMBA_CACHE_DIR"
PREFIX = "fbr-numba-cache-"


class NumbaAlreadyImportedError(RuntimeError):
    """``use_private_numba_cache`` was called after numba was imported, so numba has already read its cache dir."""


class PrivateNumbaCacheNotUsedError(RuntimeError):
    """numba would not cache into the private directory (e.g. it is not writable) and would silently fall back to
    ``__pycache__`` in site-packages, the very cache this module exists to avoid."""


@dataclass(frozen=True)
class PrivateNumbaCache:
    path: Path
    replaced: str | None  # the NUMBA_CACHE_DIR inherited from the environment, if any, which this run ignores

    def record(self) -> dict[str, object]:
        """The ``run_info.json`` entry. The temp path itself is omitted: it is random and deleted at exit."""
        return {"private": True, "replaced_inherited_cache_dir": self.replaced is not None}


def use_private_numba_cache() -> PrivateNumbaCache:
    """Point ``NUMBA_CACHE_DIR`` at a new empty temp directory, removed when the process exits.

    Call it first thing in an entry point, before anything imports numba (scanpy, decoupler, umap, pynndescent do).
    It then imports numba itself and checks that numba's cache locator really resolves into the private directory:
    numba skips an unwritable ``NUMBA_CACHE_DIR`` without a word and caches in site-packages instead, so this raises
    :class:`PrivateNumbaCacheNotUsedError` (and the record is never produced) unless the private dir is in effect.
    Child processes (subprocess, multiprocessing, joblib/loky workers) inherit the variable and so share this run's
    cache. An inherited ``NUMBA_CACHE_DIR`` is replaced with a warning, never reused: a shared cache brings the bug
    back. Raises :class:`NumbaAlreadyImportedError` if numba is already imported, since setting the variable then
    would silently do nothing.
    """
    if "numba" in sys.modules:
        raise NumbaAlreadyImportedError(
            "numba is already imported, so it has already chosen its cache directory; call "
            "use_private_numba_cache() before importing scanpy, decoupler or anything else that imports numba"
        )
    replaced = os.environ.get(ENV_VAR) or None
    if replaced is not None:
        warnings.warn(
            f"Ignoring inherited {ENV_VAR}={replaced}: this run uses its own fresh Numba cache (ADR-0013)",
            RuntimeWarning,
            stacklevel=2,
        )
    path = Path(tempfile.mkdtemp(prefix=PREFIX))
    os.environ[ENV_VAR] = str(path)
    atexit.register(_remove, path, os.getpid())
    verify_numba_cache_dir(path)
    return PrivateNumbaCache(path=path, replaced=replaced)


def _locator_probe() -> None:
    """A plain function in a real source file: numba's locator is resolved for it exactly as for a cached kernel."""


def effective_cache_path() -> Path:
    """The directory numba would cache a ``cache=True`` function into, chosen by numba's own locator chain.

    Imports numba. Uses ``numba.core.caching.CompileResultCacheImpl``, the implementation behind ``FunctionCache``
    (``njit(cache=True)``); a numba release that drops it fails loudly here."""
    from numba.core.caching import CompileResultCacheImpl

    return Path(CompileResultCacheImpl(_locator_probe)._locator.get_cache_path())


def verify_numba_cache_dir(path: Path) -> None:
    """Raise :class:`PrivateNumbaCacheNotUsedError` unless numba (imported now) caches into ``path``."""
    import numba

    configured = numba.config.CACHE_DIR
    try:
        effective = effective_cache_path().resolve()
    except Exception as exc:  # noqa: BLE001 - any failure means the private cache is not proven to be in effect
        raise PrivateNumbaCacheNotUsedError(f"Could not resolve numba's cache location: {exc!r}") from exc
    if not configured or Path(configured).resolve() != path.resolve() or not effective.is_relative_to(path.resolve()):
        raise PrivateNumbaCacheNotUsedError(
            f"numba would cache into {effective} (numba.config.CACHE_DIR={configured!r}), not the private Numba "
            f"cache {path}; the directory is probably not writable. Aborting rather than reuse a shared cache "
            "(ADR-0013)."
        )


def _remove(path: Path, owner_pid: int) -> None:
    """Delete the private cache, but only from the process that created it: a forked child that runs atexit
    handlers must not delete the directory its parent and siblings are still using."""
    if os.getpid() != owner_pid:
        return
    shutil.rmtree(path, ignore_errors=True)
    if path.exists():
        warnings.warn(f"Could not remove the private Numba cache {path}", RuntimeWarning, stacklevel=1)
