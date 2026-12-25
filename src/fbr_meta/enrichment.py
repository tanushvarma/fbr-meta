from __future__ import annotations

from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

from fbr_meta.core import benjamini_hochberg


def load_gmt(path: Path) -> dict[str, set[str]]:
    sets = {}
    with Path(path).open(encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > 2:
                sets[parts[0]] = {g for g in parts[2:] if g}
    return sets


def load_hcop_human_to_mouse(path: Path, min_evidence: int) -> dict[str, str]:
    """Human -> mouse symbol map from the pinned HCOP table, using the rule decoupler 1.9 applies to
    PROGENy and CollecTRI (liana ``get_hcop_orthologs`` + ``translate_column``): keep pairs backed by at
    least ``min_evidence`` databases, then drop human genes left with more than one mouse ortholog."""
    hcop = pd.read_csv(path, sep="\t")
    hcop = hcop[hcop["support"].str.split(",").str.len() >= min_evidence]
    pairs = hcop[["human_symbol", "mouse_symbol"]].drop_duplicates()
    n_targets = pairs.groupby("human_symbol")["mouse_symbol"].transform("size")
    unique = pairs[n_targets == 1]
    return dict(zip(unique["human_symbol"], unique["mouse_symbol"], strict=True))


def translate_gene_sets(
    sets: dict[str, set[str]], human_to_mouse: dict[str, str]
) -> tuple[dict[str, set[str]], pd.DataFrame]:
    """Translate human gene sets to mouse symbols; also return per-set mapping coverage."""
    mouse_sets, rows = {}, []
    for name, members in sets.items():
        mapped = {human_to_mouse[g] for g in members if g in human_to_mouse}
        mouse_sets[name] = mapped
        rows.append(
            {
                "pathway": name,
                "n_human": len(members),
                "n_human_mapped": sum(g in human_to_mouse for g in members),
                "n_mouse": len(mapped),
            }
        )
    return mouse_sets, pd.DataFrame(rows)


def hallmark_enrichment(
    de: pd.DataFrame,
    gene_sets: dict[str, set[str]],
    padj_cut: float = 0.05,
    lfc_cut: float = 0.5,
) -> pd.DataFrame:
    """One-sided Fisher test of significant genes per direction against the tested-gene universe.

    ``gene_sets`` must already be in mouse symbols (see ``translate_gene_sets``); genes are matched exactly.
    """
    rows = []
    for (dataset, cell_type, contrast), d in de.groupby(["dataset", "cell_type", "contrast"], sort=False):
        universe = set(d["gene"])
        sig = (d["p_adj_BH"] < padj_cut) & (d["log2FC"].abs() >= lfc_cut)
        grp, ref = contrast.split("_vs_")
        for direction, mask in ((f"up_in_{grp}", d["log2FC"] > 0), (f"up_in_{ref}", d["log2FC"] < 0)):
            hits = set(d.loc[sig & mask, "gene"])
            if not hits:
                continue
            block = []
            for name, members in gene_sets.items():
                in_set = members & universe
                overlap = hits & in_set
                table = [
                    [len(overlap), len(hits) - len(overlap)],
                    [len(in_set) - len(overlap), len(universe) - len(hits) - len(in_set) + len(overlap)],
                ]
                odds, p = fisher_exact(table, alternative="greater")
                block.append(
                    {
                        "dataset": dataset,
                        "cell_type": cell_type,
                        "contrast": contrast,
                        "direction": direction,
                        "pathway": name,
                        "n_overlap": len(overlap),
                        "n_set_tested": len(in_set),
                        "n_sig": len(hits),
                        "odds_ratio": odds,
                        "p_value": p,
                        "genes": ",".join(sorted(overlap)),
                    }
                )
            frame = pd.DataFrame(block)
            frame["p_adj_BH"] = benjamini_hochberg(frame["p_value"].to_numpy())
            rows.append(frame)
    if not rows:
        return pd.DataFrame()
    return pd.concat(rows, ignore_index=True).sort_values(["cell_type", "contrast", "direction", "p_value"])
