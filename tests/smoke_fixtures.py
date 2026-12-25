"""Tiny synthetic GEO-like inputs for the end-to-end smoke test of ``scripts/run_all.py``.

Writes, under one root directory, everything ``run_all.py`` reads: the 15 GSE175889 per-library count CSVs, the
GSE203099 dense count + metadata tables, a GSE227908 RAW tar holding all four 10x libraries, a Hallmark-style GMT,
an HCOP-style orthology table and a config.yaml derived from the repository config with tiny sizes.

Signals are planted so every branch of ``main()`` has something to compute: distinct macrophage / fibroblast /
neutrophil / endothelial / mural populations (marker blocks), severity genes moved in opposite directions by the
more-fibrotic implant of both studies, implant-vs-saline macrophage genes, and persistent fibroblast genes."""

from __future__ import annotations

import copy
import gzip
import io
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import io as sio
from scipy import sparse

from fbr_meta.config import DEFAULT_CONFIG, load_config

N_BACKGROUND = 120
SEV_UP = [f"Sevup{i}" for i in range(1, 7)]
SEV_DOWN = [f"Sevdn{i}" for i in range(1, 4)]
IVS = [f"Ivs{i}" for i in range(1, 5)]  # up in both implants vs saline (macrophages)
FIB_PERSIST = [f"Fibp{i}" for i in range(1, 5)]  # up in PCL vs saline at 1 and 6 weeks (fibroblasts)
EXTRA_NEUT = ["Ngp", "Camp", "Ltf", "Mmp8"]  # anchor markers that are not in the annotation panel
# Highly expressed in every cell, so score_genes control bins are not made of marker genes alone.
HOUSEKEEPING = [f"Hk{i:02d}" for i in range(40)]


def gene_universe(cfg: dict) -> list[str]:
    genes: list[str] = []
    for panel in cfg["markers"].values():
        genes += panel
    for prog in cfg["programs"].values():
        genes += prog
    genes += cfg["robustness"]["monocyte_filter_independent"]
    genes += cfg["robustness"]["contaminant_source"]["anchor_markers"] + EXTRA_NEUT
    genes += SEV_UP + SEV_DOWN + IVS + FIB_PERSIST
    genes += [f"Bg{i:03d}" for i in range(N_BACKGROUND)] + HOUSEKEEPING
    return list(dict.fromkeys(genes))


def _type_markers(cfg: dict) -> dict[str, set[str]]:
    m = cfg["markers"]
    return {
        "Macrophage": set(m["Macrophage"]),
        "Fibroblast": set(m["Fibroblast"]) | {"Acta2", "Postn", "Col5a1", "Fn1"},
        "Neutrophil": set(m["Neutrophil"]) | set(EXTRA_NEUT),
        "Endothelial": set(m["Endothelial"]),
        "Mural": set(m["Mural"]),
    }


def baseline(rng: np.random.Generator, genes: list[str]) -> np.ndarray:
    """Per-gene background mean shared by every library (no library-specific shift, so cells cluster by type)."""
    base = rng.uniform(0.3, 1.5, size=len(genes))
    hk = np.array([g in HOUSEKEEPING for g in genes])
    base[hk] = rng.uniform(6.0, 18.0, size=int(hk.sum()))
    return base


def simulate(
    rng: np.random.Generator,
    base: np.ndarray,
    genes: list[str],
    markers: dict[str, set[str]],
    composition: dict[str, int],
    up: dict[str, float],
) -> np.ndarray:
    """Cells x genes Poisson counts: background means, x12 on the cell type's markers, condition fold ``up``."""
    idx = {g: i for i, g in enumerate(genes)}
    blocks = []
    for ctype, n in composition.items():
        mu = base.copy()
        for g in markers[ctype]:
            mu[idx[g]] += 12.0
        for g, fold in up.items():
            mu[idx[g]] *= fold
        depth = rng.lognormal(0.0, 0.2, size=(n, 1))
        blocks.append(rng.poisson(mu[None, :] * depth))
    return np.vstack(blocks)


def gse175889_fold(cond: str) -> dict[str, float]:
    """PCL is the more-fibrotic implant (axis ECM_vs_PCL, sign -1); both implants raise IVS genes vs saline."""
    fold = {g: 1.0 for g in SEV_UP + SEV_DOWN + IVS + FIB_PERSIST}
    if cond == "PCL":
        fold.update({g: 5.0 for g in SEV_UP + FIB_PERSIST})
        fold.update({g: 0.2 for g in SEV_DOWN})
    if cond in ("PCL", "ECM"):
        fold.update({g: 5.0 for g in IVS})
    return fold


def gse227908_fold(cond: str) -> dict[str, float]:
    fold = {g: 1.0 for g in SEV_UP + SEV_DOWN}
    if cond == "MechStim":
        fold.update({g: 5.0 for g in SEV_UP})
        fold.update({g: 0.2 for g in SEV_DOWN})
    return fold


def write_inputs(root: Path, seed: int = 0) -> Path:
    """Write every synthetic input under ``root``; returns the config path to pass to run_all.py."""
    rng = np.random.default_rng(seed)
    cfg = load_config(DEFAULT_CONFIG)
    genes = gene_universe(cfg)
    markers = _type_markers(cfg)
    base = baseline(rng, genes)
    data = root / "data"
    gse_dir = data / "GSE175889_RAW"
    gs_dir = data / "gene_sets"
    for d in (gse_dir, gs_dir):
        d.mkdir(parents=True, exist_ok=True)

    g175 = cfg["gse175889"]
    libraries = [(spec["target"], spec["samples"]) for spec in g175["datasets"].values()]
    libraries.append(("Fibroblast", g175["fibroblast_6wk"]["samples"]))
    for target, samples in libraries:
        if target == "Macrophage":
            comp = {"Macrophage": 70, "Neutrophil": 16, "Fibroblast": 14}
        else:
            comp = {"Fibroblast": 70, "Mural": 12, "Endothelial": 12, "Macrophage": 12}
        for cond, gsm in samples.items():
            x = simulate(rng, base, genes, markers, comp, gse175889_fold(cond))
            cells = [f"{gsm}_{cond}-{barcode(i)}" for i in range(x.shape[0])]
            df = pd.DataFrame(x.T, index=genes, columns=cells)
            df.to_csv(gse_dir / f"{gsm}_synthetic_{cond}_counts.csv.gz", compression="gzip")
    write_provenance_inputs(rng, cfg, data, base, genes, markers)

    # GSE203099: dense genes x cells table + metadata (annotation check only).
    ext = cfg["external_studies"]
    spec = ext["GSE203099"]
    frames, meta = [], []
    for sample in spec["conditions"]:
        comp = {"Macrophage": 40, "Fibroblast": 25, "Neutrophil": 15}
        x = simulate(rng, base, genes, markers, comp, {})
        names = [f"{sample.replace(' ', '_')}_{i}" for i in range(x.shape[0])]
        frames.append(pd.DataFrame(x.T, index=genes, columns=names))
        labels = [t for t, n in comp.items() for _ in range(n)]
        meta.append(pd.DataFrame({"Sample": sample, "Initial_clustering": labels}, index=names))
    pd.concat(frames, axis=1).to_csv(data / spec["counts"], sep="\t", compression="gzip")
    pd.concat(meta).to_csv(data / spec["meta"], sep="\t", compression="gzip")

    # GSE227908: one RAW tar with the 2-week axis pair and the 4-week replicate pair.
    rep = cfg["robustness"]["severity_replicate"]
    tar_conditions = {**ext["GSE227908"]["conditions"], **rep["conditions"]}
    with tarfile.open(data / ext["GSE227908"]["tar"], "w") as tar:
        for key, cond in tar_conditions.items():
            prefix = key if "_" in key else f"{key}_synthetic"
            comp = {"Macrophage": 70, "Fibroblast": 50, "Neutrophil": 16}
            x = simulate(rng, base, genes, markers, comp, gse227908_fold(cond))
            members = {
                "matrix.mtx.gz": _mtx_bytes(sparse.csr_matrix(x.T)),
                "features.tsv.gz": _tsv_bytes([[f"ENSMUSG{i:05d}", g, "Gene Expression"] for i, g in enumerate(genes)]),
                "barcodes.tsv.gz": _tsv_bytes([[f"BC{i}-1"] for i in range(x.shape[0])]),
            }
            for suffix, payload in members.items():
                info = tarfile.TarInfo(f"{prefix}_{suffix}")
                info.size = len(payload)
                tar.addfile(info, io.BytesIO(payload))

    # Hallmark-style GMT (human symbols) + HCOP-style orthology (human upper-case -> mouse symbol).
    def human(gs: list[str]) -> list[str]:
        return [g.upper() for g in gs]

    sets = {
        "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION": human(FIB_PERSIST + ["Col1a1", "Col3a1", "Fn1", "Postn"]),
        "HALLMARK_TNFA_SIGNALING_VIA_NFKB": human(IVS + ["Il1b", "Cxcl1", "Ptgs2"]),
        "HALLMARK_INFLAMMATORY_RESPONSE": human(SEV_UP + ["Il6", "Nos2"]),
        "HALLMARK_COMPLEMENT": human(SEV_DOWN + [f"Bg{i:03d}" for i in range(5)]),
        "HALLMARK_INTERFERON_GAMMA_RESPONSE": human(cfg["programs"]["mac_ifn_gamma"]),
    }
    (gs_dir / "h.synthetic.gmt").write_text(
        "".join(f"{name}\thttp://example.org\t" + "\t".join(members) + "\n" for name, members in sets.items())
    )
    hcop = pd.DataFrame(
        {"human_symbol": [g.upper() for g in genes], "mouse_symbol": genes, "support": "Ensembl,HGNC,NCBI"}
    )
    hcop.to_csv(gs_dir / "hcop_synthetic.txt.gz", sep="\t", index=False, compression="gzip")

    small = smoke_config(cfg, gs_dir / "h.synthetic.gmt", gs_dir / "hcop_synthetic.txt.gz")
    config_path = root / "config.yaml"
    config_path.write_text(yaml.safe_dump(small, sort_keys=False))
    return config_path


def barcode(i: int, length: int = 16) -> str:
    """A deterministic ACGT barcode for cell ``i`` (no random draws, so the fixture's RNG stream is unchanged)."""
    return "".join("ACGT"[(i >> (2 * k)) & 3] for k in range(length))


def write_provenance_inputs(
    rng: np.random.Generator, cfg: dict, data: Path, base: np.ndarray, genes: list[str], markers: dict[str, set[str]]
) -> None:
    """Synthetic Provenance Audit inputs at the config's paths under ``data``: the four naive libraries, a GSE138027
    deposit that is cell-for-cell ``Macrophage_sorted`` in the 2019 format (R-mangled names, its own condition
    names, one extra all-zero gene), a GEO SOFT family file and Cherry Supplementary Tables 2 and 5."""
    p, g175 = cfg["provenance"], cfg["gse175889"]
    gse_dir = data / "GSE175889_RAW"
    target = {name: spec["target"] for name, spec in g175["datasets"].items()}
    target[g175["fibroblast_6wk"]["name"]] = "Fibroblast"
    for lib_set, gsm in p["naive"].items():
        if target[lib_set] == "Macrophage":
            comp = {"Macrophage": 70, "Neutrophil": 16, "Fibroblast": 14}
        else:
            comp = {"Fibroblast": 70, "Mural": 12, "Endothelial": 12, "Macrophage": 12}
        x = simulate(rng, base, genes, markers, comp, gse175889_fold("Saline"))
        cells = [f"{gsm}_Naive-{barcode(i, 12)}" for i in range(x.shape[0])]
        pd.DataFrame(x.T, index=genes, columns=cells).to_csv(
            gse_dir / f"{gsm}_synthetic_Naive_counts.csv.gz", compression="gzip"
        )

    spec = p["gse138027"]
    deposited = {v: k for k, v in spec["condition_names"].items()}
    frames, meta = [], []
    sorted_samples = g175["datasets"][spec["compare_to"]]["samples"]
    for lib, (cond, gsm) in enumerate(sorted_samples.items(), start=1):
        df = pd.read_csv(next(gse_dir.glob(f"{gsm}_*.csv.gz")), index_col=0)
        bcs = [c.rsplit("-", 1)[1] for c in df.columns]
        df.columns = [f"X{lib}_{bc}.1" for bc in bcs]
        frames.append(df)
        meta.append(pd.DataFrame({spec["condition_column"]: deposited[cond]}, index=[f"{lib}_{bc}-1" for bc in bcs]))
    counts = pd.concat(frames, axis=1)
    counts.loc["Zz_all_zero_2019"] = 0
    out = data / spec["counts"]
    out.parent.mkdir(parents=True, exist_ok=True)
    counts.to_csv(out, compression="gzip")
    pd.concat(meta).to_csv(data / spec["metas"], compression="gzip")

    soft = []
    t2_rows, t5 = [], {}
    for gsm, lib in p["cd45_libraries"].items():
        age = lib["table2"]["age"]
        title = f"CD45e_{'old' if lib['library_set'].endswith('old') else 'young'}_1wk_{lib['condition']}"
        soft += [f"^SAMPLE = {gsm}", f"!Sample_title = {title}", f"!Sample_characteristics_ch1 = age: {age}"]
        t2_rows.append(
            {
                "Time of harvest": p["table2_harvest"],
                "Age of animal": age,
                "Condition": lib["table2"]["condition"],
                "Cell Isolation": p["table2_isolation"],
                "Cell number after cleaning": 90,
            }
        )
        t5[lib["table5"]] = [50, 30]
    soft_path = data / p["soft"]
    soft_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(soft_path, "wt", encoding="utf-8") as fh:
        fh.write("\n".join(soft) + "\n")
    t2_path = data / p["cherry_table2"]
    t2_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(t2_rows).to_excel(t2_path, index=False)
    pd.DataFrame(t5, index=pd.Index(["0", "1"], name="Cluster")).to_csv(data / p["cherry_table5"])


def smoke_config(cfg: dict, gmt: Path, hcop: Path) -> dict:
    """The repository config with tiny sizes: same keys, same analyses, small repeats and thresholds."""
    c = copy.deepcopy(cfg)
    c["gene_sets"] = {"hallmark": str(gmt), "hcop_mouse": str(hcop)}
    c["qc"].update(
        {"min_genes": 20, "min_cells_gene": 3, "n_top_hvg": 200, "n_pcs": 10, "n_neighbors": 10}
        | {"leiden_resolution": 0.5}
    )
    c["de"]["min_cells_per_group"] = 10
    rob = c["robustness"]
    rob["monocyte_thresholds"] = [0.0, 0.5]
    rob["downsampling_repeats"] = 2
    rob["or_null_draws"] = 20
    rob["or_null_strata"] = {"max_bins": 2, "min_genes_per_bin": 20}
    rob["scrublet"]["n_prin_comps"] = 10
    cs = rob["contaminant_source"]
    cs["min_source_cells"] = 5
    cs["tipping_grid"] = [0.0, 0.05, 0.2]
    cs["leave_cells_out"] = {"n_resamples": 2, "keep_fraction": 0.5}
    return c


def _mtx_bytes(m: sparse.csr_matrix) -> bytes:
    buf = io.BytesIO()
    sio.mmwrite(buf, m.tocoo())
    return gzip.compress(buf.getvalue())


def _tsv_bytes(rows: list[list[str]]) -> bytes:
    return gzip.compress("".join("\t".join(r) + "\n" for r in rows).encode())
