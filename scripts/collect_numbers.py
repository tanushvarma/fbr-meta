#!/usr/bin/env python3
"""Collect every number the manuscript quotes from run_all.py outputs into one CSV."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import pandas as pd

from fbr_meta.config import REFERENCE_LABEL_SCENARIO, SCENARIO_INDEPENDENT, label_scenarios, load_config
from fbr_meta.run_manifest import load_manifest, record_outputs, sha256_file, start_time
from fbr_meta.stats import select_label_scenario

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

MAC_GENES = ("Retnla", "Mgl2", "Cd163", "Mrc1", "Spp1", "Il1b")


class Numbers:
    """Ledger of manuscript numbers. Every row records its Label Scenario (ADR-0010); keys of non-primary
    scenarios get a ``.{scenario}`` suffix, so un-suffixed keys always mean the Primary Label Scenario (or a
    scenario-independent number (``SCENARIO_INDEPENDENT``))."""

    def __init__(self, out: Path, primary: str = REFERENCE_LABEL_SCENARIO) -> None:
        self.out = out
        self.primary = primary
        self.rows: list[dict[str, object]] = []

    def add(self, key: str, value: object, source: str, filt: str = "", label_scenario: str | None = None) -> None:
        """Record one number. ``label_scenario`` defaults to the configured Primary Label Scenario (ordinary entries
        are read through :meth:`read`, i.e. primary rows); sensitivity entries pass their scenario explicitly."""
        if label_scenario is None:
            label_scenario = self.primary
        if label_scenario not in (self.primary, SCENARIO_INDEPENDENT):
            key = f"{key}.{label_scenario}"
        self.rows.append(
            {"key": key, "value": value, "source_file": source, "filter": filt, "label_scenario": label_scenario}
        )

    def scen(self, rows: pd.DataFrame | tuple) -> str:
        """Label Scenario of the rows a number was derived from (a frame from :meth:`read`, or one itertuples row):
        ``SCENARIO_INDEPENDENT`` when the source has no ``label_scenario`` or every row is scenario-independent,
        otherwise the primary scenario :meth:`read` selected."""
        if isinstance(rows, pd.DataFrame):
            if "label_scenario" not in rows.columns:
                return SCENARIO_INDEPENDENT
            vals = set(rows["label_scenario"].astype(str))
        else:
            vals = {str(getattr(rows, "label_scenario", SCENARIO_INDEPENDENT))}
        return SCENARIO_INDEPENDENT if vals and vals <= {SCENARIO_INDEPENDENT} else self.primary

    def read(self, rel: str, scenario: str | None = None) -> pd.DataFrame:
        """``rel`` restricted to one Label Scenario (default primary) plus scenario-independent rows."""
        return select_label_scenario(pd.read_csv(self.out / rel), scenario or self.primary)


def is_sig(df: pd.DataFrame, padj: float, lfc: float) -> pd.Series:
    return (df["p_adj_BH"] < padj) & (df["log2FC"].abs() >= lfc)


def cells(n: Numbers, cfg: dict) -> None:
    src = "cell_counts_by_type_and_condition.csv"
    cc = n.read(src)
    targets = {name: spec["target"] for name, spec in cfg["gse175889"]["datasets"].items()}
    targets[cfg["gse175889"]["fibroblast_6wk"]["name"]] = "Fibroblast"
    for study in [*cfg["external_studies"], cfg["robustness"]["severity_replicate"]["name"]]:
        targets[f"{study}:Macrophage"] = "Macrophage"
        targets[f"{study}:Fibroblast"] = "Fibroblast"
    # Neutrophils per library: the contamination source (ADR-0011) and the label-rotation composition argument.
    for dataset in sorted({key.split(":")[0] for key in targets}):
        targets[f"{dataset}:Neutrophil"] = "Neutrophil"
    for key, cell_type in targets.items():
        dataset = key.split(":")[0]
        sub = cc[(cc["dataset"] == dataset) & (cc["cell_type"] == cell_type)]
        for row in sub.itertuples():
            n.add(f"cells.{dataset}.{cell_type}.{row.condition}", int(row.n_cells), src, label_scenario=n.scen(row))


def de_tables(n: Numbers, cfg: dict) -> list[str]:
    """The DE tables the current config produces: GSE175889 (1 and 6 weeks) and each external study with DE
    contrasts. Globbing ``meta/DE_*.csv`` would also pick up tables of retired analyses left in the directory."""
    rels = ["DE_all_genes_all_datasets.csv", "DE_fibroblast_6wk_all_genes.csv"]
    studies = {name: spec for name, spec in cfg["external_studies"].items()}
    rep = cfg["robustness"]["severity_replicate"]
    studies[rep["name"]] = rep
    rels += [f"meta/DE_{name}.csv" for name, spec in sorted(studies.items()) if any(spec.get("contrasts", {}).values())]
    return [rel for rel in rels if (n.out / rel).is_file()]


def tested_cell_range(n: Numbers, cfg: dict) -> None:
    """Smallest and largest population that entered a DE test, read from the contrast arms themselves
    (``n_cells_group`` / ``n_cells_ref`` of each tested contrast, Primary Label Scenario): conditions that were
    annotated but never tested (the GSE203099 control) cannot set the range."""
    arms = []
    for rel in de_tables(n, cfg):
        de = n.read(rel)
        cols = ["dataset", "cell_type", "contrast", "n_cells_group", "n_cells_ref"]
        for r in de[cols].drop_duplicates().itertuples(index=False):
            group, ref = r.contrast.split("_vs_", 1)
            arms += [(int(r.n_cells_group), r.dataset, r.cell_type, group, rel, n.scen(de))]
            arms += [(int(r.n_cells_ref), r.dataset, r.cell_type, ref, rel, n.scen(de))]
    if not arms:
        return
    # Full-tuple order: arms tied on (n_cells, dataset, cell_type, condition) break on (rel, scenario), so the
    # reported source never depends on set iteration order (PYTHONHASHSEED).
    arms = sorted(set(arms))
    filt = "per contrast arm (n_cells_group / n_cells_ref) of the configured DE tables"
    for which, (n_cells, dataset, cell_type, condition, rel, sc) in (("min", arms[0]), ("max", arms[-1])):
        n.add(f"cells.tested.{which}", n_cells, rel, filt, sc)
        n.add(f"cells.tested.{which}_population", f"{dataset} {cell_type} {condition}", rel, filt, sc)


def concordance(n: Numbers) -> None:
    src = "meta/annotation_vs_authors_GSE203099.csv"
    tab = n.read(src).set_index("cell_type")
    for cell_type, row in tab.iterrows():
        top = row.idxmax()
        n.add(
            f"gse203099.concordance.{cell_type}",
            f"{int(row.max())} of {int(row.sum())} carry author label {top}",
            src,
            label_scenario=SCENARIO_INDEPENDENT,
        )


def macrophage_genes(n: Numbers) -> None:
    src = "DE_all_genes_all_datasets.csv"
    de = n.read(src)
    d = de[(de["dataset"] == "Macrophage_sorted") & (de["contrast"] == "ECM_vs_PCL")].set_index("gene")
    for g in MAC_GENES:
        if g not in d.index:
            n.add(f"mac.ECM_vs_PCL.{g}", "not tested", src, "dataset=Macrophage_sorted")
            continue
        r = d.loc[g]
        filt = "dataset=Macrophage_sorted, contrast=ECM_vs_PCL"
        n.add(f"mac.ECM_vs_PCL.{g}.log2FC", round(float(r["log2FC"]), 2), src, filt)
        n.add(f"mac.ECM_vs_PCL.{g}.pct_ECM", round(100 * float(r["pct_expr_group"]), 1), src, filt)
        n.add(f"mac.ECM_vs_PCL.{g}.pct_PCL", round(100 * float(r["pct_expr_ref"]), 1), src, filt)
        n.add(f"mac.ECM_vs_PCL.{g}.padj", float(r["p_adj_BH"]), src, filt)


# (dataset, contrast, direction, pathway) of Hallmark rows quoted in the Results.
HALLMARK_REPORTED = (
    ("Macrophage_sorted", "ECM_vs_Saline", "up_in_Saline", "HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
    ("Macrophage_sorted", "ECM_vs_Saline", "up_in_Saline", "HALLMARK_INTERFERON_GAMMA_RESPONSE"),
    ("Macrophage_sorted", "ECM_vs_PCL", "up_in_PCL", "HALLMARK_INFLAMMATORY_RESPONSE"),
    ("Macrophage_sorted", "ECM_vs_PCL", "up_in_PCL", "HALLMARK_COMPLEMENT"),
    ("Fibroblast_sorted", "PCL_vs_Saline", "up_in_PCL", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"),
)


def hallmark_reported(n: Numbers) -> None:
    src = "pathway_enrichment_hallmark.csv"
    enr = n.read(src)
    for dataset, contrast, direction, pathway in HALLMARK_REPORTED:
        hit = enr[
            (enr["dataset"] == dataset)
            & (enr["contrast"] == contrast)
            & (enr["direction"] == direction)
            & (enr["pathway"] == pathway)
        ]
        key = f"hallmark.{dataset}.{contrast}.{direction}.{pathway.removeprefix('HALLMARK_')}"
        if hit.empty:
            n.add(key, "not tested", src, label_scenario=n.scen(enr))
            continue
        row, sc = hit.iloc[0], n.scen(hit)
        n.add(f"{key}.n_genes", int(row["n_overlap"]), src, "significant genes in the set", sc)
        n.add(f"{key}.padj", float(row["p_adj_BH"]), src, label_scenario=sc)


def fibroblast_de(n: Numbers, padj: float, lfc: float) -> None:
    src = "DE_all_genes_all_datasets.csv"
    de = n.read(src)
    fib = de[de["dataset"] == "Fibroblast_sorted"]
    for contrast in ("PCL_vs_Saline", "ECM_vs_Saline", "ECM_vs_PCL"):
        d = fib[fib["contrast"] == contrast]
        sig = is_sig(d, padj, lfc)
        filt = f"padj<{padj}, |log2FC|>={lfc}"
        grp, ref = contrast.split("_vs_")
        sc = n.scen(d)
        n.add(f"fib.{contrast}.n_DE", int(sig.sum()), src, filt, label_scenario=sc)
        n.add(f"fib.{contrast}.n_up", int((sig & (d["log2FC"] > 0)).sum()), src, f"{filt}, higher in {grp}", sc)
        n.add(f"fib.{contrast}.n_down", int((sig & (d["log2FC"] < 0)).sum()), src, f"{filt}, higher in {ref}", sc)
    src = "pathway_enrichment_hallmark.csv"
    enr = n.read(src)
    emt = enr[
        (enr["cell_type"] == "Fibroblast")
        & (enr["contrast"] == "PCL_vs_Saline")
        & (enr["direction"] == "up_in_PCL")
        & (enr["pathway"] == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION")
    ]
    if not emt.empty:
        sc = n.scen(emt)
        n.add("fib.PCL_vs_Saline.hallmark_EMT.n_genes", int(emt["n_overlap"].iloc[0]), src, label_scenario=sc)
        n.add("fib.PCL_vs_Saline.hallmark_EMT.padj", float(emt["p_adj_BH"].iloc[0]), src, label_scenario=sc)
    for ct, prefix in (("Fibroblast", "fib"), ("Macrophage", "mac")):
        ct_enr = enr[enr["cell_type"] == ct]
        n.add(
            f"{prefix}.hallmark.n_significant_pathway_hits",
            int((ct_enr["p_adj_BH"] < 0.05).sum()),
            src,
            "p_adj_BH<0.05",
            n.scen(ct_enr),
        )
    nc_src = "robustness/fibroblast_noncycling_DE.csv"
    if (n.out / nc_src).is_file():
        nc = n.read(nc_src)
        for contrast in ("PCL_vs_Saline", "ECM_vs_Saline", "ECM_vs_PCL"):
            d = nc[nc["contrast"] == contrast]
            n.add(
                f"fib.noncycling.{contrast}.n_DE",
                int(is_sig(d, padj, lfc).sum()),
                nc_src,
                f"padj<{padj}, |log2FC|>={lfc}",
                n.scen(d),
            )


def implant_vs_saline(n: Numbers, cfg: dict) -> None:
    src = "implant_vs_saline_macrophage.csv"
    ivs = n.read(src)
    n_sets = sum(spec["target"] == "Macrophage" for spec in cfg["gse175889"]["datasets"].values())
    both = " and ".join(cfg["implant_vs_saline"]["contrasts"])
    for label, k in (("min", int(cfg["implant_vs_saline"]["min_library_sets"])), ("all", n_sets)):
        for direction in ("up", "down"):
            hits = ivs[ivs[f"n_sets_{direction}"] >= k]
            filt = f"significant and {direction} in {both} in >= {k} of {n_sets} GSE175889 macrophage library sets"
            n.add(f"implant.mac.n_{direction}_{label}_sets", len(hits), src, filt)
            n.add(f"implant.mac.{direction}_{label}_sets_genes", ";".join(hits["gene"]), src, filt)


def implant_universe(n: Numbers) -> None:
    src = "implant_vs_saline_macrophage.csv"
    imp = n.read(src)
    filt = "genes tested in >= 1 library set"
    n.add("implant.mac.n_genes_tested", int(imp["gene"].nunique()), src, filt, n.scen(imp))


def severity(n: Numbers) -> None:
    src = "meta/meta_severity_axis.csv"
    sev = n.read(src)
    for ct in ("Macrophage", "Fibroblast"):
        s = sev[sev["cell_type"] == ct]
        up, dn = s[s["n_studies_up"] == 2], s[s["n_studies_down"] == 2]
        sc = n.scen(s)
        filt = "significant and up in more-fibrotic implant in both studies"
        n.add(f"severity.{ct}.n_up_both", len(up), src, filt, sc)
        n.add(f"severity.{ct}.n_down_both", len(dn), src, label_scenario=sc)
        n.add(f"severity.{ct}.up_genes", ";".join(up["gene"]), src, label_scenario=sc)
        n.add(f"severity.{ct}.down_genes", ";".join(dn["gene"]), src, label_scenario=sc)
    src = "robustness/cross_study_pair_stats.csv"
    ps = n.read(src)
    for row in ps.itertuples():
        sc = n.scen(row)
        n.add(f"severity.{row.cell_type}.spearman_all_genes", row.spearman_all_genes, src, label_scenario=sc)
        n.add(
            f"severity.{row.cell_type}.overlap_up_odds_ratio", row.or_haldane_up, src, "Haldane +0.5 on all cells", sc
        )
        n.add(f"severity.{row.cell_type}.n_genes_shared", row.n_genes_shared, src, label_scenario=sc)
        if hasattr(row, "overlap_or_up_ci95_low"):
            n.add(
                f"severity.{row.cell_type}.overlap_up_2x2",
                f"both={row.n_up_both}, A_only={row.n_up_A_only}, B_only={row.n_up_B_only}, neither={row.n_up_neither}",
                src,
                label_scenario=sc,
            )
            n.add(
                f"severity.{row.cell_type}.overlap_up_or_ci95",
                f"{row.overlap_or_up_ci95_low}-{row.overlap_or_up_ci95_high}",
                src,
                label_scenario=sc,
            )
            n.add(
                f"severity.{row.cell_type}.overlap_up_null_or",
                f"median={row.null_or_up_median}, p95={row.null_or_up_p95}, emp_p={row.null_or_up_emp_p}",
                src,
                label_scenario=sc,
            )


def timecourse(n: Numbers) -> None:
    src = "fibroblast_1wk_vs_6wk.csv"
    tc = n.read(src)
    counts = tc.groupby(["contrast", "category"]).size()
    for (contrast, category), k in counts.items():
        if category != "not_significant":
            n.add(f"timecourse.{contrast}.{category}", int(k), src, label_scenario=SCENARIO_INDEPENDENT)
    pers = tc[(tc["contrast"] == "PCL_vs_Saline") & (tc["category"] == "persistent")]
    for name, sign in (("up", 1), ("down", -1)):
        genes = ";".join(pers.loc[pers["direction"] * sign > 0, "gene"])
        n.add(f"timecourse.PCL_vs_Saline.persistent_{name}_genes", genes, src, label_scenario=SCENARIO_INDEPENDENT)


def pseudobulk(n: Numbers) -> None:
    src = "robustness/pseudobulk_macrophage_GSE175889.csv"
    pb = n.read(src)
    for contrast, d in pb.groupby("contrast"):
        n.add(f"pseudobulk.{contrast}.n_genes_tested", int(d["gene"].nunique()), src, "genes after count filter")
        for cut in (0.05, 0.1):
            hits = d[d["padj"] < cut].sort_values("padj")
            n.add(f"pseudobulk.{contrast}.n_padj_lt_{cut}", len(hits), src)
        n.add(f"pseudobulk.{contrast}.genes_padj_lt_0.1", ";".join(d[d["padj"] < 0.1]["gene"]), src)


def discordance(n: Numbers) -> None:
    src = "robustness/macrophage_library_pair_rho.csv"
    rho = n.read(src)
    for row in rho.itertuples():
        n.add(f"libraries.{row.contrast}.{row.dataset_a}_vs_{row.dataset_b}.rho", row.spearman_rho, src)
    src = "robustness/gse175889_label_permutation_audit.csv"
    audit = n.read(src)
    for tset, d in audit.groupby("target_set"):
        for i, row in enumerate(d.itertuples(), start=1):
            n.add(
                f"audit.{tset}.rank{i}",
                f"{row.mapping_ref_to_target} (identity={row.is_identity}, mean rho={row.mean_spearman_rho})",
                src,
                label_scenario=n.scen(d),
            )
    rot_src = "robustness/gse175889_contrast_rotation_audit.csv"
    if (n.out / rot_src).is_file():
        rot = n.read(rot_src)
        for tset, d in rot.groupby("target_set"):
            top = d.iloc[0]
            ident = d[d["is_identity"]].iloc[0]
            n.add(
                f"audit_contrast.{tset}.top",
                (
                    f"{top.mapping_ref_to_target} (PCL_vs_Saline rho={top.rho_PCL_vs_Saline}, "
                    f"ECM_vs_PCL rho={top.rho_ECM_vs_PCL}, mean={top.mean_contrast_rho})"
                ),
                rot_src,
            )
            n.add(
                f"audit_contrast.{tset}.identity",
                (
                    f"PCL_vs_Saline rho={ident.rho_PCL_vs_Saline}, "
                    f"ECM_vs_PCL rho={ident.rho_ECM_vs_PCL}, mean={ident.mean_contrast_rho}"
                ),
                rot_src,
            )
            for which, row in (("top", top), ("identity", ident)):
                for col in [c for c in rot.columns if c.startswith("rho_")] + ["mean_contrast_rho"]:
                    filt = f"reference_set={row.reference_set}, mapping={row.mapping_ref_to_target}"
                    n.add(f"audit_contrast.{tset}.{which}.{col}", row[col], rot_src, filt, n.scen(d))


def monocyte_filter(n: Numbers, padj: float, lfc: float) -> None:
    """Independent monocyte panel only; the original filter scored the panel it filtered on (circular), so its
    outputs stay on disk for provenance but are not quoted."""
    sev = n.read("meta/meta_severity_axis.csv")
    mac = sev[sev["cell_type"] == "Macrophage"]
    severity_genes = {
        # (genes, sign of ECM_vs_PCL log2FC that keeps them in the severity direction, label)
        "up": (set(mac.loc[mac["n_studies_up"] == 2, "gene"]), -1, "higher in PCL"),
        "down": (set(mac.loc[mac["n_studies_down"] == 2, "gene"]), 1, "higher in ECM"),
    }
    # Independent (non-overlapping) monocyte filter across both GSE175889 and GSE227908
    indep_ret_src = "robustness/monocyte_filter_independent_retention.csv"
    indep_de_src = "robustness/sensitivity_monocyte_filtered_independent_DE.csv"
    if (n.out / indep_ret_src).is_file() and (n.out / indep_de_src).is_file():
        iret = n.read(indep_ret_src)
        for row in iret.itertuples():
            n.add(
                f"monocyte_filter_indep.{row.dataset}.t{row.monocyte_threshold:g}.pct_excluded.{row.condition}",
                row.pct_excluded,
                indep_ret_src,
            )
        ide = n.read(indep_de_src)
        ds_signs = {"Macrophage_sorted": -1, "GSE227908": 1}
        for (ds_name, thr), d in ide.groupby(["source_dataset", "monocyte_threshold"]):
            ds_sign = ds_signs[ds_name]
            for name, (genes, _, _) in severity_genes.items():
                dir_sign = ds_sign if name == "up" else -ds_sign
                kept = d[d["gene"].isin(genes) & is_sig(d, padj, lfc) & (dir_sign * d["log2FC"] > 0)]
                n.add(
                    f"monocyte_filter_indep.{ds_name}.t{thr:g}.severity_{name}_retained",
                    f"{len(kept)} of {len(genes)}",
                    indep_de_src,
                    f"independent monocyte score <= {thr:g}, {ds_name}",
                )


def _support_counts(n: Numbers, sup: pd.DataFrame, src: str, prefix: str, filt: str) -> None:
    """'k of N (T tested)' for every source in a severity_gene_support() table (symmetric same & opposite)."""
    sc = n.scen(sup)
    for col in [c for c in sup.columns if c.endswith("_sig_same_direction")]:
        name = col.removesuffix("_sig_same_direction")
        tested = int(sup[f"{name}_same_direction"].notna().sum())
        rules = [
            "same_direction",
            "opposite_direction",
            "sig_same_direction",
            "sig_opposite_direction",
            "sig_same_fdr_only",
            "sig_opposite_fdr_only",
        ]
        for rule in rules:
            rcol = f"{name}_{rule}"
            if rcol not in sup.columns:
                continue
            k = int(sup[rcol].eq(True).sum())
            n.add(f"{prefix}.{name}.{rule}", f"{k} of {len(sup)} ({tested} tested)", src, filt, sc)


def severity_support(n: Numbers, cfg: dict) -> None:
    src = "robustness/macrophage_severity_gene_support.csv"
    filt = "macrophage severity genes (both studies), GSE175889 ECM_vs_PCL"
    sup_mac = n.read(src)
    _support_counts(n, sup_mac, src, "severity_support", filt)
    if "pseudobulk_p_adj" in sup_mac.columns:
        n_hi = int((sup_mac["pseudobulk_p_adj"] > 0.99).sum())
        n.add("severity_support.pseudobulk.n_padj_gt_0.99", f"{n_hi} of {len(sup_mac)}", src, filt)
        padj_pb = sup_mac.set_index("gene")["pseudobulk_p_adj"].dropna()
        if not padj_pb.empty:
            n.add("severity_support.pseudobulk.padj_max", float(padj_pb.max()), src, filt)
            n.add("severity_support.pseudobulk.padj_min", float(padj_pb.min()), src, filt)
            n.add("severity_support.pseudobulk.padj_min_gene", padj_pb.idxmin(), src, filt)

    rep = cfg["robustness"]["severity_replicate"]["name"]
    src = f"robustness/severity_gene_support_{rep}.csv"
    if not (n.out / src).is_file():
        logger.warning("%s not found; skipping replicate check numbers", src)
        return
    for ct, sup in n.read(src).groupby("cell_type"):
        filt = f"{ct} severity genes (both studies), {rep} MechStim_vs_Standard"
        _support_counts(n, sup, src, f"severity_replicate.{ct}", filt)
        sc = n.scen(sup)
        for _, r in sup.iterrows():
            gfilt = f"cell_type={ct}, {rep} MechStim_vs_Standard"
            n.add(f"severity_replicate.{ct}.{r['gene']}.log2FC", r[f"{rep}_log2FC"], src, gfilt, sc)
            n.add(f"severity_replicate.{ct}.{r['gene']}.padj", r[f"{rep}_p_adj"], src, gfilt, sc)


def qc_and_downsampling(n: Numbers) -> None:
    dbl_src = "robustness/doublet_summary.csv"
    if (n.out / dbl_src).is_file():
        dbl = n.read(dbl_src)
        for row in dbl[dbl["headline"]].itertuples():
            n.add(
                f"qc.doublets.{row.dataset}.{row.condition}.{row.library}.n_called",
                f"{row.n_called}/{row.n_cells} ({row.status})",
                dbl_src,
                f"Scrublet on all cells, top-k at x{row.multiplier:g} expected rate",
            )
    frac_src = "robustness/contaminant_source_fraction.csv"
    if (n.out / frac_src).is_file():
        frac = n.read(frac_src)
        for row in frac[frac["variant"] == "primary"].itertuples():
            n.add(
                f"qc.contaminant_source.{row.dataset}.{row.condition}.{row.library}.estimated_fraction",
                f"{row.estimated_fraction:.4f} ({row.source_status})",
                frac_src,
                "anchor-marker estimate, all anchors and source cells",
            )
    tip_src = "robustness/contaminant_source_tipping.csv"
    if (n.out / tip_src).is_file():
        tip = n.read(tip_src)
        for row in tip[tip["variant"] == "primary"].itertuples():
            val = "never" if pd.isna(row.tipping_fraction) else f"{row.tipping_fraction:g}"
            n.add(f"qc.contaminant_source.{row.dataset}.{row.gene}.{row.mode}.tipping_fraction", val, tip_src)
    ds_de_src = "robustness/downsampling_de_stability.csv"
    if (n.out / ds_de_src).is_file():
        ds_de = n.read(ds_de_src)
        for (ds, contrast), g in ds_de.groupby(["dataset", "contrast"]):
            q25, med, q75 = int(g["n_DE"].quantile(0.25)), int(g["n_DE"].median()), int(g["n_DE"].quantile(0.75))
            n.add(
                f"downsampling.de.{ds}.{contrast}",
                f"n_per_group={int(g['n_per_group'].iloc[0])}, median={med} (IQR {q25}-{q75})",
                ds_de_src,
                label_scenario=n.scen(g),
            )
    ds_ov_src = "robustness/downsampling_overlap_stability.csv"
    if (n.out / ds_ov_src).is_file():
        for row in n.read(ds_ov_src).itertuples():
            val = (
                f"baseline={row.n_baseline}, >=80%_repeats={row.n_retained_ge_80pct}, "
                f"100%_repeats={row.n_retained_100pct}, median_rate={row.median_retention_rate}"
            )
            n.add(f"downsampling.overlap.{row.analysis}", val, ds_ov_src, label_scenario=n.scen(row))


def hallmark_coverage(n: Numbers) -> None:
    src = "hallmark_mouse_coverage.csv"
    cov = n.read(src)
    n.add("hallmark.n_human_gene_entries", int(cov["n_human"].sum()), src, label_scenario=SCENARIO_INDEPENDENT)
    filt = "HCOP, >=3 sources, one mouse ortholog"
    n.add("hallmark.n_mapped_to_mouse", int(cov["n_human_mapped"].sum()), src, filt, SCENARIO_INDEPENDENT)
    pct = round(100 * cov["n_human_mapped"].sum() / cov["n_human"].sum(), 1)
    n.add("hallmark.pct_mapped", pct, src, label_scenario=SCENARIO_INDEPENDENT)


def decoupler(n: Numbers) -> None:
    for name, source, candidates in (
        ("PROGENy.TGFb", "progeny", ("TGFb",)),
        ("CollecTRI.Myc", "collectri", ("Myc", "MYC")),
    ):
        path = n.out / "robustness" / f"fibroblast_{source}_mean_by_condition.csv"
        if not path.is_file():
            continue
        tab = pd.read_csv(path, index_col=0)
        col = next((c for c in candidates if c in tab.columns), None)
        if col is None:
            continue
        for cond, val in tab[col].items():
            rel = str(path.relative_to(n.out))
            n.add(f"fib.{name}.{cond}", round(float(val), 3), rel, label_scenario=SCENARIO_INDEPENDENT)


def scenario_summary(n: Numbers, cfg: dict) -> None:
    """Per-scenario sensitivity keys (label_scenario_summary.csv). GSE227908 concordance is reported for every
    scenario and never used to choose one."""
    src = "robustness/label_scenario_summary.csv"
    if not (n.out / src).is_file():
        return
    summ = pd.read_csv(n.out / src)
    for row in summ.to_dict("records"):
        scen = row["label_scenario"]
        for d in ("up", "down"):
            n.add(f"scenario.severity.Macrophage.n_{d}", int(row[f"n_severity_{d}"]), src, label_scenario=scen)
            n.add(f"scenario.severity.Macrophage.or_{d}", row[f"or_haldane_{d}"], src, "Haldane", label_scenario=scen)
            n.add(
                f"scenario.severity.Macrophage.or_{d}_ci95",
                f"{row[f'or_{d}_ci95_low']}-{row[f'or_{d}_ci95_high']}",
                src,
                "Woolf",
                label_scenario=scen,
            )
            n.add(
                f"scenario.severity.Macrophage.or_{d}_null_p",
                row[f"null_or_{d}_emp_p"],
                src,
                "matched null",
                label_scenario=scen,
            )
        n.add("scenario.implant_vs_saline.n_genes", int(row["n_implant_vs_saline"]), src, label_scenario=scen)
        for col in (c for c in summ.columns if c.startswith("pseudobulk_")):
            contrast = col.removeprefix("pseudobulk_").removesuffix("_n_padj_lt_0.05")
            # NaN = the contrast was not available under this scenario (distinct from 0 significant genes).
            val = "unavailable" if pd.isna(row[col]) else int(row[col])
            n.add(f"scenario.pseudobulk.{contrast}.n_padj_lt_0.05", val, src, label_scenario=scen)
        sev_cols = [c for c in summ.columns if c.startswith("sev_")]
        kept = sum(row[c] != "absent" for c in sev_cols)
        n.add(
            "scenario.severity.Macrophage.n_reference_genes_kept",
            f"{kept} of {len(sev_cols)}",
            src,
            "reference = as_deposited severity genes",
            label_scenario=scen,
        )


def contaminant_anchors(n: Numbers) -> None:
    """Per Label Scenario: Anchor Markers dropped because they are severity genes under that scenario."""
    src = "robustness/contaminant_source_fraction.csv"
    if not (n.out / src).is_file():
        return
    frac = pd.read_csv(n.out / src, keep_default_na=False)
    if "anchors_dropped" not in frac.columns:
        return
    for (scen, ds), grp in frac.groupby(["label_scenario", "dataset"], sort=False):
        dropped = sorted({a for v in grp["anchors_dropped"].astype(str) for a in v.split(";") if a})
        n.add(
            f"qc.contaminant_source.{ds}.anchors_dropped",
            ";".join(dropped) or "none",
            src,
            "anchor markers that are severity genes under this scenario",
            label_scenario=scen,
        )


def fibroblast_audit(n: Numbers) -> None:
    src = "robustness/fibroblast_label_permutation_audit.csv"
    if not (n.out / src).is_file():
        return
    audit = pd.read_csv(n.out / src)
    for tset, grp in audit.groupby("target_set"):
        ident = grp[grp["is_identity"]]
        n.add(
            f"fib_label_audit.{tset}.rank_as_deposited",
            f"{int(ident['rank_in_target'].iloc[0])} of {len(grp)}",
            src,
            label_scenario=SCENARIO_INDEPENDENT,
        )
        n.add(
            f"fib_label_audit.{tset}.rho_as_deposited",
            float(ident["mean_spearman_rho"].iloc[0]),
            src,
            label_scenario=SCENARIO_INDEPENDENT,
        )
        best = grp.sort_values("mean_spearman_rho", ascending=False).iloc[0]
        n.add(
            f"fib_label_audit.{tset}.best_mapping",
            best["mapping_ref_to_target"],
            src,
            label_scenario=SCENARIO_INDEPENDENT,
        )


def mural(n: Numbers) -> None:
    src = "robustness/mural_reassignment.csv"
    if not (n.out / src).is_file():
        return
    tab = pd.read_csv(n.out / src)
    for ds, grp in tab.groupby("dataset", sort=False):
        n.add(
            f"mural.{ds}.n_fibroblast_to_mural",
            int(grp["n_fibroblast_to_mural"].sum()),
            src,
            label_scenario=SCENARIO_INDEPENDENT,
        )
        n.add(f"mural.{ds}.n_mural", int(grp["n_mural"].sum()), src, label_scenario=SCENARIO_INDEPENDENT)


def annotation_sensitivity(n: Numbers) -> None:
    re_src = "robustness/annotation_reassignment.csv"
    if (n.out / re_src).is_file():
        for (variant, ds), grp in n.read(re_src).groupby(["variant", "dataset"], sort=False):
            for col in ("n_moved_in", "n_moved_out"):
                n.add(f"annotation.{variant}.{ds}.{col}", int(grp[col].sum()), re_src, "into/out of Macrophage")
    g_src = "robustness/annotation_sensitivity_per_gene.csv"
    if (n.out / g_src).is_file():
        for (variant, ds), grp in n.read(g_src).groupby(["variant", "dataset"], sort=False):
            kept = grp["direction_kept"].astype("boolean")
            n.add(
                f"annotation.{variant}.{ds}.n_direction_kept",
                f"{int(kept.sum())} of {int(kept.notna().sum())}",
                g_src,
                "severity genes, variant annotation",
            )


PROVENANCE_FILES = (
    "gse138027_identity.csv",
    "age_audit.csv",
    "naive_anchor_audit.csv",
    "naive_injection_audit.csv",
    "cd45_young_old_permutation_audit.csv",
    "scenario_annotations.csv",
    "provenance_summary.csv",
    "provenance_summary.json",
)


def provenance_current(out: Path) -> None:
    """Every Provenance Audit output must exist and be recorded in this run's manifest by producer ``provenance``
    with its current hash (outputs left over from another run, or edited since, raise)."""
    missing = [f for f in PROVENANCE_FILES if not (out / "provenance" / f).is_file()]
    if missing:
        raise FileNotFoundError(f"Provenance Audit outputs missing (run scripts/run_provenance.py): {missing}")
    run_id = json.loads((out / "run_info.json").read_text()).get("run_id")
    manifest = load_manifest(out)
    if manifest.get("run_id") != run_id:
        raise RuntimeError(f"run_manifest.json belongs to run {manifest.get('run_id')}, run_info.json to {run_id}")
    summary_run = json.loads((out / "provenance" / "provenance_summary.json").read_text()).get("run_id")
    if summary_run != run_id:
        raise RuntimeError(f"the Provenance Audit annotates run {summary_run}, not this run {run_id}")
    recorded = {e["path"]: e for e in manifest["files"] if e["root"] == "results"}
    for f in PROVENANCE_FILES:
        entry = recorded.get(f"provenance/{f}")
        if entry is None or entry["producer"] != "provenance":
            raise RuntimeError(f"provenance/{f} is not a provenance output of this run: rerun run_provenance.py")
        if entry["sha256"] != sha256_file(out / "provenance" / f):
            raise RuntimeError(f"provenance/{f} changed since run_provenance.py recorded it")


def provenance(n: Numbers) -> None:
    """Provenance Audit (ADR-0012): scenario-independent keys ``provenance.GSE138027.*``, ``age_audit.*`` and
    ``naive_audit.*``. The block is required: missing or stale outputs raise."""
    provenance_current(n.out)
    si = SCENARIO_INDEPENDENT
    src = "provenance/gse138027_identity.csv"
    ident = pd.read_csv(n.out / src, dtype={"n_mismatch": "Int64", "max_abs_diff": "Int64"})
    summ = pd.read_json(n.out / "provenance" / "provenance_summary.json", typ="series")
    n.add("provenance.GSE138027.outcome", summ["gse138027_outcome"], "provenance/provenance_summary.json", "", si)
    for r in ident[ident["same_condition_label"]].itertuples():
        key = f"provenance.GSE138027.{r.condition_b}"
        filt = f"{r.library_a} vs {r.library_b}"
        for col in (
            "identical_exact_shape",
            "identical_modulo_zero_genes",
            "identical_on_intersection",
            "n_cells_intersect",
            "n_genes_intersect",
            "n_mismatch",
            "nnz_a",
            "total_umi_a",
        ):
            val = getattr(r, col)
            n.add(f"{key}.{col}", rank_value(val) if col == "n_mismatch" else val, src, filt, si)
    n.add(
        "provenance.GSE138027.n_identical_pairs",
        int(ident["identical_modulo_zero_genes"].sum()),
        src,
        "identical_modulo_zero_genes over all 9 pairs",
        si,
    )

    src = "provenance/age_audit.csv"
    for r in pd.read_csv(n.out / src).itertuples():
        key = f"age_audit.{r.library_set}.{r.condition}"
        for col in (
            "geo_age",
            "n_cells_pre_qc",
            "n_cells_post_qc",
            "table2_cells",
            "table5_cells",
            "table2_le_pre_qc",
            "table5_le_pre_qc",
            "classification",
        ):
            n.add(f"{key}.{col}", getattr(r, col), src, r.gsm, si)
    ages = pd.read_csv(n.out / src)
    for r in ages.drop_duplicates("condition").itertuples():
        filt = f"{r.gsm} vs {r.opposite_age_gsm}"
        n.add(f"age_audit.table2_vs_table5.{r.condition}", r.table2_vs_table5, src, filt, si)
    n.add(
        "age_audit.table2_vs_table5.overall",
        summ["tables_age_relation"],
        "provenance/provenance_summary.json",
        "per-condition relations",
        si,
    )

    src = "provenance/naive_anchor_audit.csv"
    for (role, lib_set), grp in pd.read_csv(n.out / src).groupby(["role", "library_set"], sort=False):
        key = f"naive_audit.anchor.{lib_set}"
        top = grp.iloc[0]
        n.add(f"{key}.closest", top["closest"], src, role, si)
        n.add(f"{key}.matches_expectation", bool(top["matches_expectation"]), src, role, si)
        n.add(f"{key}.n_gated", int(top["n_gated"]), src, role, si)
        n.add(f"{key}.low_power", bool(top["low_power"]), src, role, si)
        for r in grp.itertuples():
            n.add(f"{key}.{r.condition}.rank", rank_value(r.rank), src, f"{role}; rmsd_log_cpm", si)

    src = "provenance/naive_injection_audit.csv"
    inj = pd.read_csv(n.out / src)
    for tset, grp in inj[inj["primary"]].groupby("target_set", sort=False):
        key = f"naive_audit.injection.{tset}"
        _ranks(n, key, grp, src, "subset centring (primary)")
    src = "provenance/cd45_young_old_permutation_audit.csv"
    perm = pd.read_csv(n.out / src)
    _ranks(n, "naive_audit.young_old", perm, src, "4-library centring")
    n.add(
        "naive_audit.existing_audit_reproduced",
        summ["existing_six_permutation_audit_reproduced"],
        "provenance/provenance_summary.json",
        "naive-free subset-centred P(4,3) rows == six-permutation audit",
        si,
    )


def rank_value(value: object) -> object:
    """A nullable integer (rank, mismatch count) as a Python int, or ``undetermined`` when missing (never
    ``int(nan)``, never a float such as ``0.0``)."""
    return "undetermined" if pd.isna(value) else int(value)


def _ranks(n: Numbers, key: str, df: pd.DataFrame, src: str, filt: str) -> None:
    """rank1 (every tied rank-1 mapping, ``" | "``-joined), its rho, the number tied, and the identity rank."""
    si = SCENARIO_INDEPENDENT
    top = df[(df["rank"] == 1).fillna(False).astype(bool)]
    n.add(f"{key}.rank1", " | ".join(top["mapping_ref_to_target"]) or "undetermined", src, filt, si)
    n.add(f"{key}.rank1_rho", float(top["mean_spearman_rho"].iloc[0]) if len(top) else "undetermined", src, filt, si)
    n.add(f"{key}.n_tied_rank1", len(top), src, filt, si)
    ident = rank_value(df.loc[df["is_identity"], "rank"].iloc[0])
    n.add(f"{key}.identity_rank", ident if ident == "undetermined" else f"{ident} of {len(df)}", src, filt, si)


def unique_keys(rows: list[dict[str, object]]) -> None:
    keys = pd.Series([r["key"] for r in rows])
    dup = sorted(set(keys[keys.duplicated()]))
    if dup:
        raise ValueError(f"Duplicate ledger keys: {dup[:10]}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("results_v3"))
    ap.add_argument("--config", type=Path, default=None)
    args = ap.parse_args()
    since = start_time()
    cfg = load_config(args.config)
    padj, lfc = float(cfg["de"]["padj_cut"]), float(cfg["de"]["lfc_cut"])

    n = Numbers(args.out, label_scenarios(cfg).primary)
    cells(n, cfg)
    tested_cell_range(n, cfg)
    concordance(n)
    macrophage_genes(n)
    fibroblast_de(n, padj, lfc)
    hallmark_reported(n)
    implant_vs_saline(n, cfg)
    implant_universe(n)
    severity(n)
    timecourse(n)
    pseudobulk(n)
    discordance(n)
    monocyte_filter(n, padj, lfc)
    severity_support(n, cfg)
    hallmark_coverage(n)
    decoupler(n)
    qc_and_downsampling(n)
    scenario_summary(n, cfg)
    contaminant_anchors(n)
    fibroblast_audit(n)
    mural(n)
    annotation_sensitivity(n)
    provenance(n)
    unique_keys(n.rows)
    ledger = args.out / "numbers_for_manuscript.csv"
    pd.DataFrame(n.rows).to_csv(ledger, index=False)
    logger.info("Wrote %d numbers to %s", len(n.rows), ledger)
    # Allowlist: never re-claim a file another producer (e.g. run_provenance) wrote within the same floored second.
    record_outputs(args.out, args.out, "results", "collect_numbers", since, only=[ledger])


if __name__ == "__main__":
    main()
