from __future__ import annotations

import gzip
import io
import logging
import tarfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import io as sio
from scipy import sparse

logger = logging.getLogger(__name__)


def resolve_data_dir(path: Path) -> Path:
    path = path.expanduser()
    if path.is_dir():
        return path
    if path.is_file() and tarfile.is_tarfile(path):
        dest = path.with_suffix("")
        dest.mkdir(exist_ok=True)
        with tarfile.open(path) as tar:
            members = [m for m in tar.getmembers() if m.isfile() and "/" not in m.name and ".." not in m.name]
            tar.extractall(dest, members=members)
        logger.info("Extracted %d files to %s", len(members), dest)
        return dest
    raise FileNotFoundError(f"Data path not found or unsupported archive: {path}")


def load_gse175889_sample(data_dir: Path, gsm: str, condition: str) -> Any:
    import anndata as ad

    hits = sorted(data_dir.glob(f"{gsm}_*.csv.gz"))
    if len(hits) != 1:
        raise FileNotFoundError(f"Expected 1 file for {gsm} in {data_dir}, found {len(hits)}")
    df = pd.read_csv(hits[0], index_col=0)
    n_dup = int(df.index.duplicated().sum())
    if n_dup:
        logger.info("%s: summing counts over %d duplicate gene-symbol rows", gsm, n_dup)
        df = df.groupby(level=0, sort=False).sum()
    adata = ad.AnnData(X=sparse.csr_matrix(df.T.values.astype(np.float32)))
    adata.obs_names = [f"{gsm}:{c}" for c in df.columns]
    adata.var_names = df.index.astype(str)
    adata.obs["sample"] = gsm
    adata.obs["condition"] = condition
    return adata


def sum_duplicate_genes(x: sparse.spmatrix, genes: list[str]) -> tuple[sparse.csr_matrix, list[str]]:
    """Collapse a cells x genes matrix onto unique gene symbols (first-seen order), summing duplicate columns."""
    codes, uniques = pd.factorize(pd.Index(genes, dtype=str))
    if len(uniques) == len(genes):
        return sparse.csr_matrix(x), list(uniques)
    logger.info("Summing counts over %d duplicate gene-symbol columns", len(genes) - len(uniques))
    agg = sparse.csr_matrix((np.ones(len(genes), dtype=np.float32), (np.arange(len(genes)), codes)))
    return sparse.csr_matrix(x @ agg), list(uniques)


def load_gse175889_dataset(data_dir: Path, samples: dict[str, str]) -> Any:
    import anndata as ad

    parts = [load_gse175889_sample(data_dir, gsm, cond) for cond, gsm in samples.items()]
    adata = ad.concat(parts, join="outer", fill_value=0)
    adata.X = sparse.csr_matrix(adata.X)
    adata.obs["condition"] = pd.Categorical(adata.obs["condition"], categories=list(samples))
    return adata


def load_dense_txt(data_dir: Path, spec: dict[str, Any]) -> Any:
    import anndata as ad

    meta = pd.read_csv(data_dir / spec["meta"], sep="\t", index_col=0)
    meta = meta[meta["Sample"].isin(spec["conditions"])]
    genes: list[str] = []
    blocks = []
    keep_idx = None
    cells = None
    for chunk in pd.read_csv(data_dir / spec["counts"], sep="\t", index_col=0, chunksize=2000):
        if keep_idx is None:
            mask = chunk.columns.isin(meta.index)
            keep_idx = np.where(mask)[0]
            cells = chunk.columns[mask]
        genes.extend(chunk.index.astype(str))
        blocks.append(sparse.csr_matrix(chunk.values[:, keep_idx].astype(np.float32)))

    x, unique_genes = sum_duplicate_genes(sparse.vstack(blocks).T.tocsr(), genes)
    adata = ad.AnnData(X=x)
    adata.obs_names = list(cells)
    adata.var_names = unique_genes
    adata.obs["sample"] = meta.loc[cells, "Sample"].values
    adata.obs["condition"] = adata.obs["sample"].map(spec["conditions"]).values
    adata.obs["author_label"] = meta.loc[cells, "Initial_clustering"].values
    return adata


def resolve_10x_prefix(member_names: list[str], key: str) -> str:
    """Find the file prefix of a 10x sample inside a GEO RAW tar from a GSM accession or a full prefix
    (``GSM7110609`` -> ``GSM7110609_<suffix>``), so the config need not know the uploader's suffix."""
    suffix = "_matrix.mtx.gz"
    hits = sorted(
        n.removesuffix(suffix)
        for n in member_names
        if n.endswith(suffix) and (n.removesuffix(suffix) == key or n.startswith(f"{key}_"))
    )
    if len(hits) != 1:
        raise FileNotFoundError(f"Expected one *{suffix} for {key} in the tar, found {hits}")
    return hits[0]


def load_10x_tar(data_dir: Path, spec: dict[str, Any]) -> Any:
    import anndata as ad

    parts = []
    with tarfile.open(data_dir / spec["tar"]) as tar:
        names = tar.getnames()

        def _read(member_name: str):
            fobj = tar.extractfile(member_name)
            if fobj is None:
                raise FileNotFoundError(f"Missing {member_name} inside {spec['tar']}")
            return gzip.open(io.BytesIO(fobj.read()))

        for key, cond in spec["conditions"].items():
            prefix = resolve_10x_prefix(names, key)
            mtx = sio.mmread(_read(f"{prefix}_matrix.mtx.gz")).T.tocsr().astype(np.float32)
            feats = pd.read_csv(_read(f"{prefix}_features.tsv.gz"), sep="\t", header=None)
            bcs = pd.read_csv(_read(f"{prefix}_barcodes.tsv.gz"), sep="\t", header=None)[0]
            adata = ad.AnnData(X=mtx)
            adata.obs_names = [f"{key}:{b}" for b in bcs]
            adata.var_names = feats[1].astype(str).values
            adata.var_names_make_unique()
            adata.obs["sample"] = key
            adata.obs["condition"] = cond
            parts.append(adata)

    merged = ad.concat(parts, join="outer", fill_value=0)
    merged.X = sparse.csr_matrix(merged.X)
    return merged
