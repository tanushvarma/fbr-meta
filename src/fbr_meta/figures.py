from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from fbr_meta.config import REFERENCE_LABEL_SCENARIO
from fbr_meta.stats import select_label_scenario

OKABE_ITO = {
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#999999",
}
CONDITION_COLORS = {"ECM": OKABE_ITO["blue"], "PCL": OKABE_ITO["vermillion"], "Saline": OKABE_ITO["grey"]}
CATEGORY_COLORS = {
    "persistent": OKABE_ITO["vermillion"],
    "resolved": OKABE_ITO["sky"],
    "below_detection_late": OKABE_ITO["sky"],
    "late": OKABE_ITO["green"],
    "below_detection_early": OKABE_ITO["green"],
    "reversed": OKABE_ITO["purple"],
}
CATEGORY_LABELS = {
    "persistent": "Persistent",
    "resolved": "No longer significant at 6 wk",
    "below_detection_late": "Below detection at 6 wk",
    "late": "Late",
    "below_detection_early": "Below detection at 1 wk",
    "reversed": "Reversed",
}
HATCHED = {"below_detection_late", "below_detection_early"}
MAC_PROGRAMS = ("mac_type2", "mac_type17_response", "mac_phagocytic", "mac_monocyte_like")
PROGRAM_LABELS = {
    "mac_type2": "Type 2",
    "mac_type17_response": "Type 17 / IL-1",
    "mac_phagocytic": "Phagocytic",
    "mac_monocyte_like": "Monocyte-like",
}


def _style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "legend.frameon": False,
            "pdf.fonttype": 42,
        }
    )


def _panel(ax, letter: str) -> None:
    ax.text(-0.26, 1.04, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")


def _save(fig, out: Path, name: str) -> list[Path]:
    """Write ``name`` as PDF and PNG; returns the paths written."""
    out.mkdir(parents=True, exist_ok=True)
    paths = [out / f"{name}.{ext}" for ext in ("pdf", "png")]
    for path in paths:
        fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return paths


def _overlapping_labels(ax, texts: list, avoid: list, pad_px: float = 2.0) -> list[tuple[int, int]]:
    """Pairs ``(i, j)`` of overlapping label indices; ``j == -1`` marks a clash with an ``avoid`` artist. Avoid
    artists are padded by ``pad_px`` so a label merely touching a line or spine also counts as a clash."""
    renderer = ax.figure.canvas.get_renderer()
    boxes = [t.get_window_extent(renderer) for t in texts]
    blocks = [a.get_window_extent(renderer).padded(pad_px) for a in avoid]
    pairs = [(i, j) for i in range(len(boxes)) for j in range(i + 1, len(boxes)) if boxes[i].overlaps(boxes[j])]
    pairs += [(i, -1) for i, box in enumerate(boxes) if any(box.overlaps(b) for b in blocks)]
    return pairs


def _labels_to_drop(clashes: list[tuple[int, int]]) -> set[int]:
    """Labels to drop for one placement pass: every label that clashes with an ``avoid`` artist, then the
    lower-priority label of each remaining label pair. A pair whose higher-priority member is already dropped is
    resolved by that drop, so an innocent neighbour is not dropped alongside it."""
    drop = {i for i, j in clashes if j == -1}
    for i, j in sorted(c for c in clashes if c[1] != -1):
        if i not in drop and j not in drop:
            drop.add(j)  # j > i: lower priority
    return drop


def _segments_cross(a: np.ndarray, b: np.ndarray) -> bool:
    """Whether segments ``a`` and ``b`` (2x2 arrays of endpoints) properly intersect."""

    def orient(p, q, r) -> float:
        return float((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))

    d1, d2 = orient(b[0], b[1], a[0]), orient(b[0], b[1], a[1])
    d3, d4 = orient(a[0], a[1], b[0]), orient(a[0], a[1], b[1])
    return d1 * d2 < 0 and d3 * d4 < 0


def _label_column(ax, labels: pd.DataFrame, x: str, y: str, avoid: tuple = (), gap_px: float = 18.0) -> list | None:
    """Stack labels for a tight cluster in a column just left of it, one leader line each.

    Labels go to column slots by the assignment of minimum total leader length, which never has two crossing
    leaders (swapping the ends of two crossing segments always shortens their sum); crossings are still checked.
    Returns the text artists, or ``None`` (drawing nothing) when the column would not fit inside the axes, when a
    label would overlap another or an ``avoid`` artist (stat text, legend), or when two leaders would cross."""
    from scipy.optimize import linear_sum_assignment

    if labels.empty:
        return []
    ax.figure.canvas.draw()
    pts = ax.transData.transform(labels[[x, y]].to_numpy(dtype=float))
    genes = [str(g) for g in labels["gene"]]
    box = ax.get_window_extent()
    dpi = ax.figure.dpi
    step = 6 * 1.3 * dpi / 72  # 6 pt labels with 30% leading
    width = max(len(g) for g in genes) * 6 * 0.62 * dpi / 72  # generous italic glyph width
    right = pts[:, 0].min() - gap_px
    span = step * (len(genes) - 1)
    top = min(max(pts[:, 1].mean() + span / 2, box.y0 + step * 0.6 + span), box.y1 - step * 0.6)
    if right - width < box.x0 or top - span < box.y0 + step * 0.6:
        return None
    slots = np.column_stack([np.full(len(genes), right + 2.0), top - step * np.arange(len(genes))])
    ends = pts - [3.0, 0.0]
    cost = np.linalg.norm(slots[:, None, :] - ends[None, :, :], axis=2)
    slot_of, point_of = linear_sum_assignment(cost)
    leaders = [np.array([slots[k], ends[i]]) for k, i in zip(slot_of, point_of, strict=True)]
    if any(_segments_cross(a, b) for n, a in enumerate(leaders) for b in leaders[n + 1 :]):
        return None
    inv = ax.transData.inverted()
    texts, lines = [], []
    for k, i in zip(slot_of, point_of, strict=True):
        lx, ly = inv.transform((right, slots[k, 1]))
        texts.append(ax.text(lx, ly, genes[i], ha="right", va="center", fontsize=6, style="italic", zorder=5))
        seg = inv.transform(leaders[len(lines)])
        lines += ax.plot(seg[:, 0], seg[:, 1], color="0.45", lw=0.45, zorder=4, scalex=False, scaley=False)
    ax.figure.canvas.draw()
    if _overlapping_labels(ax, texts, list(avoid)):
        for artist in texts + lines:
            artist.remove()
        return None
    return texts


def _label_genes(
    ax, labels: pd.DataFrame, x: str, y: str, points: pd.DataFrame, avoid: tuple = (), repel: tuple = ()
) -> list[str]:
    """Label ``labels`` (rows in priority order, with a ``gene`` column) with leader lines, repelled from each other,
    from every plotted point in ``points``, from the ``avoid`` artists (legends, annotation text; never overlapped)
    and from the ``repel`` artists (reference lines, spines; pushed away from but not checked).

    If labels still overlap after adjustment, the lowest-priority label of each colliding pair is dropped and the
    rest are placed again, so every label drawn is legible. Returns the genes labelled, in priority order."""
    from adjustText import adjust_text

    keep = list(range(len(labels)))
    px, py = points[x].to_numpy(dtype=float), points[y].to_numpy(dtype=float)
    while keep:
        rows = labels.iloc[keep]
        xs, ys = rows[x].to_numpy(dtype=float), rows[y].to_numpy(dtype=float)
        texts = [
            ax.text(xv, yv, str(g), fontsize=6, style="italic", zorder=5)
            for xv, yv, g in zip(xs, ys, rows["gene"], strict=True)
        ]
        arrows_before = set(ax.patches)
        adjust_text(
            texts,
            x=px,
            y=py,
            target_x=xs,
            target_y=ys,
            objects=[*avoid, *repel] or None,
            ax=ax,
            arrowprops={"arrowstyle": "-", "color": "0.45", "lw": 0.45, "shrinkA": 0, "shrinkB": 1.5},
            expand=(1.3, 1.4),
            force_text=(0.5, 0.8),
            force_static=(0.3, 0.5),
        )
        ax.figure.canvas.draw()
        clashes = _overlapping_labels(ax, texts, list(avoid))
        if not clashes:
            return [str(g) for g in rows["gene"]]
        drop = _labels_to_drop(clashes)
        for artist in texts + [p for p in ax.patches if p not in arrows_before]:
            artist.remove()
        keep = [k for idx, k in enumerate(keep) if idx not in drop]
    return []


def _neglog10(p: pd.Series) -> pd.Series:
    return -np.log10(p.clip(lower=1e-300))


def _read(path: Path, scenario: str) -> pd.DataFrame:
    """CSV rows of one Label Scenario plus scenario-independent rows (whole file if it has no label_scenario)."""
    return select_label_scenario(pd.read_csv(path), scenario)


def _volcano(ax, d: pd.DataFrame, padj: float, lfc: float) -> None:
    """Figure 1B: ECM vs PCL volcano. Significant genes are coloured by the sign of log2FC from the same mapping the
    colour key below the axes is drawn from; the most extreme genes of each direction are labelled. An empty
    contrast gets an "unavailable" note instead of NaN axis limits."""
    if d.empty:
        ax.text(0.5, 0.5, "ECM vs PCL contrast unavailable", transform=ax.transAxes, ha="center", va="center")
        ax.set_xticks([])
        ax.set_yticks([])
        return
    key = {
        "Higher in ECM": CONDITION_COLORS["ECM"],
        "Higher in PCL": CONDITION_COLORS["PCL"],
        "Not significant": OKABE_ITO["grey"],
    }
    d["nlp"] = _neglog10(d["p_adj_BH"])
    sig = (d["p_adj_BH"] < padj) & (d["log2FC"].abs() >= lfc)
    colors = np.where(
        ~sig, key["Not significant"], np.where(d["log2FC"] > 0, key["Higher in ECM"], key["Higher in PCL"])
    )
    ax.scatter(d["log2FC"], d["nlp"], s=4, c=colors, linewidths=0, alpha=0.8, rasterized=True)
    up, dn = d[sig & (d["log2FC"] > 0)], d[sig & (d["log2FC"] < 0)]
    zero = ax.axvline(0, color="black", lw=0.4)
    ax.set_xlabel("log2 fold change, ECM vs PCL")
    ax.set_ylabel("-log10 FDR (cell-level, capped at 300)")
    ax.legend(
        [plt.Line2D([], [], ls="", marker="o", ms=3, mec="none", mfc=c) for c in key.values()],
        list(key),
        title=f"FDR < {padj} and |log2 fold change| >= {lfc}",
        loc="upper center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=3,
        fontsize=6,
        title_fontsize=6,
        columnspacing=1.0,
        handletextpad=0.3,
    )
    ax.set_ylim(top=d["nlp"].max() * 1.15)  # headroom so labels of genes at the FDR cap sit above the points
    lo, hi = d["log2FC"].min(), d["log2FC"].max()
    ax.set_xlim(min(lo, 0) - 0.15 * (hi - lo), max(hi, 0) + 0.05 * (hi - lo))  # room for labels left of the cluster
    top = pd.concat([up.nlargest(6, "log2FC"), dn.nsmallest(6, "log2FC")])
    # The zero line and the y-axis are checked, not only repelled: a label touching either is not legible.
    _label_genes(ax, top, "log2FC", "nlp", d, avoid=(zero, ax.spines["left"]))


def figure1(res: Path, out: Path, padj: float, lfc: float, scenario: str = REFERENCE_LABEL_SCENARIO) -> list[Path]:
    _style()
    fig = plt.figure(figsize=(7.2, 6.8))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.0], hspace=0.65, wspace=0.55)

    ax = fig.add_subplot(grid[0, 0])
    prog = _read(res / "program_scores_by_condition.csv", scenario)
    prog = prog[(prog["dataset"] == "Macrophage_sorted") & prog["program"].isin(MAC_PROGRAMS)]
    conditions = ["Saline", "PCL", "ECM"]
    vmax = prog["mean_score"].abs().max()
    for i, program in enumerate(MAC_PROGRAMS):
        for j, cond in enumerate(conditions):
            row = prog[(prog["program"] == program) & (prog["condition"] == cond)]
            if row.empty:
                continue
            sc = ax.scatter(
                j,
                i,
                s=20 + 280 * float(row["frac_above_zero"].iloc[0]),
                c=[float(row["mean_score"].iloc[0])],
                cmap="RdBu_r",
                vmin=-vmax,
                vmax=vmax,
                edgecolors="black",
                linewidths=0.3,
            )
    ax.set_xticks(range(len(conditions)), conditions)
    ax.set_yticks(range(len(MAC_PROGRAMS)), [PROGRAM_LABELS[p] for p in MAC_PROGRAMS])
    ax.set_xlim(-0.6, len(conditions) - 0.4)
    ax.set_ylim(-0.6, len(MAC_PROGRAMS) - 0.4)
    ax.set_xlabel("Condition (sorted macrophages, 1 wk)")
    cbar = fig.colorbar(sc, ax=ax, fraction=0.05, pad=0.04)
    cbar.set_label("Mean program score (a.u.)")
    for frac in (0.25, 0.5, 1.0):
        ax.scatter(
            [], [], s=20 + 280 * frac, c="white", edgecolors="black", linewidths=0.3, label=f"{int(frac * 100)}%"
        )
    ax.legend(
        title="Cells with score > 0",
        loc="upper center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=3,
        fontsize=6,
        title_fontsize=6,
        columnspacing=1.5,
        labelspacing=1.2,
        handletextpad=0.8,
    )
    _panel(ax, "A")

    ax = fig.add_subplot(grid[0, 1])
    de = _read(res / "DE_all_genes_all_datasets.csv", scenario)
    _volcano(ax, de[(de["dataset"] == "Macrophage_sorted") & (de["contrast"] == "ECM_vs_PCL")].copy(), padj, lfc)
    _panel(ax, "B")

    ax = fig.add_subplot(grid[1, :])
    enr = _read(res / "pathway_enrichment_hallmark.csv", scenario)
    enr = enr[(enr["cell_type"] == "Fibroblast") & enr["contrast"].isin(["PCL_vs_Saline", "ECM_vs_Saline"])]
    enr = enr[enr["direction"].isin(["up_in_PCL", "up_in_ECM"]) & (enr["n_overlap"] > 0)]
    top = enr.sort_values("p_adj_BH").groupby("contrast", sort=False).head(8)
    top = top.assign(
        label=top["pathway"].str.removeprefix("HALLMARK_").str.replace("_", " ").str.capitalize(),
        score=_neglog10(top["p_adj_BH"]),
    )
    order = top.sort_values(["contrast", "score"], ascending=[False, True])
    y = np.arange(len(order))
    ax.barh(
        y,
        order["score"],
        color=[CONDITION_COLORS["PCL"] if c.startswith("PCL") else CONDITION_COLORS["ECM"] for c in order["contrast"]],
        height=0.7,
    )
    tick_labels = [
        f"{lbl} ({c.split('_')[0]}, {n})"
        for lbl, c, n in zip(order["label"], order["contrast"], order["n_overlap"], strict=True)
    ]
    ax.set_yticks(y, tick_labels, fontsize=6)
    ax.axvline(-np.log10(0.05), color="black", lw=0.5, ls="--")
    ax.set_xlabel("-log10 FDR, Hallmark enrichment of fibroblast genes up vs saline (overlapping genes in parentheses)")
    handles = [plt.Rectangle((0, 0), 1, 1, color=CONDITION_COLORS[k]) for k in ("PCL", "ECM")]
    ax.legend(handles, ["PCL vs saline", "ECM vs saline"], loc="lower right")
    _panel(ax, "C")
    return _save(fig, out, "figure1_material_programs")


def _severity_panel(ax, long: pd.DataFrame, sev: pd.DataFrame, cell_type: str, letter: str) -> None:
    a = long[(long["study"] == "GSE175889") & (long["contrast"] == "ECM_vs_PCL") & (long["cell_type"] == cell_type)]
    b = long[
        (long["study"] == "GSE227908") & (long["contrast"] == "MechStim_vs_Standard") & (long["cell_type"] == cell_type)
    ]
    m = a.set_index("gene")[["log2FC"]].join(b.set_index("gene")[["log2FC"]], lsuffix="_a", rsuffix="_b", how="inner")
    m["x"], m["y"] = -m["log2FC_a"], m["log2FC_b"]
    s = sev[sev["cell_type"] == cell_type].set_index("gene")
    up = m.index.intersection(s.index[s["n_studies_up"] == 2])
    dn = m.index.intersection(s.index[s["n_studies_down"] == 2])
    ax.scatter(m["x"], m["y"], s=3, c=OKABE_ITO["grey"], linewidths=0, alpha=0.6, rasterized=True)
    ax.scatter(m.loc[up, "x"], m.loc[up, "y"], s=10, c=OKABE_ITO["vermillion"], label=f"Up in both ({len(up)})")
    ax.scatter(m.loc[dn, "x"], m.loc[dn, "y"], s=10, c=OKABE_ITO["blue"], label=f"Down in both ({len(dn)})")
    rho = spearmanr(m["x"], m["y"])[0]
    # Above the plot area, right-aligned opposite the title: inside it, the text ran into the x = 0 line whenever
    # that line sat near the left edge (Fig 2B).
    stat = ax.text(
        1.0,
        1.02,
        f"Spearman rho = {rho:.2f}\nn = {len(m)} genes",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=7,
    )
    ax.axhline(0, color="black", lw=0.4)
    ax.axvline(0, color="black", lw=0.4)
    ax.set_xlabel("log2 fold change, PCL vs ECM (GSE175889)")
    ax.set_ylabel("log2 fold change, stimulated vs\nstandard silicone (GSE227908)")
    ax.set_title(cell_type, fontsize=8, loc="left", pad=12)
    legend = ax.legend(loc="lower right", fontsize=6)
    # Up genes by joint magnitude first, then every down gene (most extreme first); labels that cannot be placed
    # without overlap are dropped lowest-priority first.
    up_top = m.loc[up].assign(gene=up, mag=lambda x: x["x"] + x["y"]).nlargest(8, "mag")
    dn_all = m.loc[dn].assign(gene=dn, mag=lambda x: x["x"] + x["y"]).nsmallest(len(dn), "mag")
    column = _label_column(ax, dn_all, "x", "y", avoid=(stat, legend))
    if column is None:  # no clean column left of the down genes: place them with the up genes instead
        _label_genes(ax, pd.concat([up_top, dn_all]), "x", "y", m, avoid=(stat, legend))
    else:
        _label_genes(ax, up_top, "x", "y", m, avoid=(stat, legend, *column))
    _panel(ax, letter)


def figure2(res: Path, out: Path, scenario: str = REFERENCE_LABEL_SCENARIO) -> list[Path]:
    _style()
    long = _read(res / "meta" / "meta_all_contrasts_long.csv", scenario)
    sev = _read(res / "meta" / "meta_severity_axis.csv", scenario)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4))
    fig.subplots_adjust(wspace=0.48)
    _severity_panel(axes[0], long, sev, "Macrophage", "A")
    _severity_panel(axes[1], long, sev, "Fibroblast", "B")
    return _save(fig, out, "figure2_severity_axis")


def figure3(res: Path, out: Path) -> list[Path]:
    _style()
    tc = pd.read_csv(res / "fibroblast_1wk_vs_6wk.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), gridspec_kw={"width_ratios": [1, 1.3]})
    fig.subplots_adjust(wspace=0.35)

    ax = axes[0]
    counts = tc[tc["category"] != "not_significant"].groupby(["contrast", "category"]).size().unstack(fill_value=0)
    counts = counts.reindex(columns=list(CATEGORY_COLORS), fill_value=0)
    counts = counts.reindex(["PCL_vs_Saline", "ECM_vs_Saline", "ECM_vs_PCL"]).dropna(how="all")
    bottom = np.zeros(len(counts))
    for cat, color in CATEGORY_COLORS.items():
        hatched = cat in HATCHED
        ax.bar(
            range(len(counts)),
            counts[cat],
            bottom=bottom,
            facecolor=color,
            edgecolor="white",
            linewidth=0.4 if hatched else 0,
            hatch="////" if hatched else None,
            alpha=0.75 if hatched else 1.0,
            label=CATEGORY_LABELS[cat],
            width=0.65,
        )
        bottom += counts[cat].to_numpy()
    ax.set_xticks(range(len(counts)), [c.replace("_vs_", " vs\n") for c in counts.index])
    ax.set_ylabel("Fibroblast genes (count)")
    ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, columnspacing=1.0)
    _panel(ax, "A")

    ax = axes[1]
    d = tc[tc["contrast"] == "PCL_vs_Saline"].dropna(subset=["log2FC_early", "log2FC_late"])
    colors = d["category"].map(CATEGORY_COLORS).fillna(OKABE_ITO["grey"])
    ax.scatter(d["log2FC_early"], d["log2FC_late"], s=4, c=colors, linewidths=0, alpha=0.8, rasterized=True)
    pers = d[d["category"] == "persistent"].assign(mag=lambda x: x["log2FC_early"].abs() + x["log2FC_late"].abs())
    ax.axhline(0, color="black", lw=0.4)
    ax.axvline(0, color="black", lw=0.4)
    ax.set_xlabel("log2 fold change, PCL vs saline, 1 week")
    ax.set_ylabel("log2 fold change, PCL vs saline, 6 weeks")
    _label_genes(ax, pers.nlargest(10, "mag"), "log2FC_early", "log2FC_late", d)
    _panel(ax, "B")
    return _save(fig, out, "figure3_fibroblast_persistence")


def figure_s1(res: Path, out: Path, scenario: str = REFERENCE_LABEL_SCENARIO) -> list[Path]:
    _style()
    rho = _read(res / "robustness" / "macrophage_library_pair_rho.csv", scenario)
    rho["pair"] = rho["dataset_a"].str.replace("_", " ") + " / " + rho["dataset_b"].str.replace("_", " ")
    mat = rho.pivot_table(index="pair", columns="contrast", values="spearman_rho")
    audit = pd.read_csv(res / "robustness" / "gse175889_label_permutation_audit.csv")

    fig, axes = plt.subplots(2, 1, figsize=(7.2, 7.0), gridspec_kw={"height_ratios": [0.8, 1.5]})
    fig.subplots_adjust(hspace=0.45)
    ax = axes[0]
    im = ax.imshow(mat.to_numpy(), cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(mat.shape[1]), [c.replace("_vs_", " vs ") for c in mat.columns])
    ax.set_yticks(range(mat.shape[0]), mat.index)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            ax.text(j, i, f"{mat.iat[i, j]:.2f}", ha="center", va="center", fontsize=7)
    cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
    cbar.set_label("Spearman rho of log2 fold changes")
    _panel(ax, "A")

    ax = axes[1]
    ax.axis("off")
    cells = []
    row_colors = []
    for tset, grp in audit.groupby("target_set", sort=False):
        for rank_idx, r in enumerate(grp.itertuples(), start=1):
            cells.append(
                [
                    tset.replace("_", " "),
                    str(rank_idx),
                    r.mapping_ref_to_target,
                    "yes" if r.is_identity else "no",
                    f"{r.mean_spearman_rho:.3f}",
                ]
            )
            row_colors.append(["#fde8d7"] * 5 if r.is_identity else ["white"] * 5)
    table = ax.table(
        cellText=cells,
        cellColours=row_colors,
        colLabels=["CD45-enriched set", "Rank", "Sorted label -> CD45 label", "As deposited", "Mean rho"],
        colWidths=[0.17, 0.07, 0.50, 0.14, 0.12],
        loc="center",
        cellLoc="left",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(6.3)
    table.scale(1, 1.25)
    _panel(ax, "B")
    return _save(fig, out, "figure_s1_library_discordance")


SEVERITY_STATUS_COLORS = {"up": OKABE_ITO["vermillion"], "down": OKABE_ITO["blue"], "absent": OKABE_ITO["grey"]}


def figure_s2(res: Path, out: Path) -> list[Path]:
    """Label Scenario sensitivity (ADR-0010): per scenario, which reference-scenario severity genes stay severity
    genes (A) and the severity-axis overlap OR with 95% CI against the external study (B)."""
    _style()
    summ = pd.read_csv(res / "robustness" / "label_scenario_summary.csv")
    scenarios = summ["label_scenario"].tolist()
    gene_cols = [c for c in summ.columns if c.startswith("sev_")]
    fig, axes = plt.subplots(
        1, 2, figsize=(7.2, max(3.0, 0.16 * len(gene_cols) + 1.2)), gridspec_kw={"width_ratios": [1, 1.4]}
    )
    fig.subplots_adjust(wspace=0.55)

    ax = axes[0]
    for j, scen in enumerate(scenarios):
        status = summ.loc[summ["label_scenario"] == scen, gene_cols].iloc[0]
        ax.scatter(
            [j] * len(gene_cols),
            range(len(gene_cols)),
            c=[SEVERITY_STATUS_COLORS.get(v, OKABE_ITO["grey"]) for v in status],
            s=18,
            linewidths=0,
        )
    ax.set_xticks(range(len(scenarios)), [s.replace("_", " ") for s in scenarios], rotation=30, ha="right")
    ax.set_yticks(range(len(gene_cols)), [c.removeprefix("sev_") for c in gene_cols], fontsize=6)
    ax.set_xlim(-0.6, len(scenarios) - 0.4)
    ax.invert_yaxis()
    for lab, col in SEVERITY_STATUS_COLORS.items():
        ax.scatter([], [], c=col, s=18, label=lab)
    ax.legend(frameon=False, fontsize=6, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.set_title("Reference severity genes", fontsize=8)
    _panel(ax, "A")

    ax = axes[1]
    offsets = {"up": -0.12, "down": 0.12}
    for d, off in offsets.items():
        y = np.arange(len(scenarios)) + off
        est = summ[f"or_haldane_{d}"].to_numpy(dtype=float)
        lo = summ[f"or_{d}_ci95_low"].to_numpy(dtype=float)
        hi = summ[f"or_{d}_ci95_high"].to_numpy(dtype=float)
        col = SEVERITY_STATUS_COLORS[d]
        ax.errorbar(est, y, xerr=[est - lo, hi - est], fmt="o", ms=4, color=col, lw=0.8, capsize=2, label=d)
    ax.axvline(1.0, color="black", lw=0.4, ls="--")
    ax.set_xscale("log")
    ax.set_yticks(range(len(scenarios)), [s.replace("_", " ") for s in scenarios])
    ax.invert_yaxis()
    ax.set_xlabel("Severity-axis overlap OR (Haldane, 95% CI)")
    ax.legend(frameon=False, fontsize=6, title="direction", title_fontsize=6)
    _panel(ax, "B")
    return _save(fig, out, "figure_s2_label_scenarios")
