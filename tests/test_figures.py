"""Figure annotation: gene labels never overlap, every requested label is accounted for, and the keys say what the
colours mean."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_rgb

from fbr_meta import figures


def _texts(ax) -> list:
    return [t for t in ax.texts if t.get_text() and t.get_fontstyle() == "italic"]


def _leaders(ax) -> list[np.ndarray]:
    """Leader segments in display coordinates: column leaders (thin grey lines) and adjustText arrows."""
    segs = [
        ax.transData.transform(line.get_xydata())
        for line in ax.lines
        if line.get_color() == "0.45" and len(line.get_xydata()) == 2
    ]
    for t in ax.texts:
        patch = getattr(t, "arrow_patch", None)
        if patch is not None and not t.get_text():
            segs.append(ax.transData.transform(np.array([t.xyann, t.xy], dtype=float)))
    return segs


def _no_crossings(segs: list[np.ndarray]) -> bool:
    return not any(figures._segments_cross(a, b) for n, a in enumerate(segs) for b in segs[n + 1 :])


def test_segments_cross_detects_a_proper_crossing_only():
    x = np.array([[0.0, 0.0], [1.0, 1.0]])
    assert figures._segments_cross(x, np.array([[0.0, 1.0], [1.0, 0.0]]))
    assert not figures._segments_cross(x, np.array([[0.0, 1.0], [1.0, 2.0]]))  # parallel
    assert not figures._segments_cross(x, np.array([[2.0, 0.0], [3.0, 1.0]]))  # disjoint


def test_label_column_leaders_never_cross():
    fig, ax = plt.subplots(figsize=(3, 3))
    ax.set_xlim(-4, 1)
    ax.set_ylim(-2, 2)
    # nearly level points whose x order disagrees with their y order: stacking by y alone crosses leaders here
    cluster = pd.DataFrame(
        {"x": [-0.2, -0.9, -0.5, -0.3, -0.8], "y": [-0.5, -0.52, -0.54, -0.56, -0.58], "gene": list("ABCDE")}
    )
    texts = figures._label_column(ax, cluster, "x", "y")
    assert texts is not None and len(texts) == 5
    assert _no_crossings(_leaders(ax))
    plt.close(fig)


def test_label_column_backs_off_when_an_avoid_artist_covers_the_column():
    fig, ax = plt.subplots(figsize=(3, 3))
    ax.set_xlim(-4, 1)
    ax.set_ylim(-2, 2)
    cluster = pd.DataFrame({"x": [-0.5, -0.4], "y": [-0.5, -0.6], "gene": ["Aaaa", "Bbbb"]})
    blocker = ax.text(-2.5, -0.55, "STAT TEXT BLOCK", fontsize=12, ha="center", va="center")
    n_lines = len(ax.lines)
    assert figures._label_column(ax, cluster, "x", "y", avoid=(blocker,)) is None
    assert _texts(ax) == [] and len(ax.lines) == n_lines  # nothing left behind
    plt.close(fig)


def test_labels_to_drop_spares_the_neighbour_of_a_label_dropped_for_an_avoid_clash():
    # label 0 hits the legend and overlaps label 1: dropping 0 resolves both, so 1 stays
    assert figures._labels_to_drop([(0, 1), (0, -1)]) == {0}
    assert figures._labels_to_drop([(0, 1)]) == {1}


@pytest.fixture
def captured(monkeypatch):
    """Keep figures open instead of saving them, so their artists can be inspected."""
    figs = []

    def keep(fig, out, name):
        figs.append(fig)
        return []

    monkeypatch.setattr(figures, "_save", keep)
    yield figs
    plt.close("all")


def test_label_genes_never_overlap_and_drop_lowest_priority_first():
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots(figsize=(1.6, 1.4))
    pts = pd.DataFrame({"x": rng.normal(0, 0.05, 40), "y": rng.normal(0, 0.05, 40)})
    pts["gene"] = [f"Gene{i:02d}" for i in range(len(pts))]
    ax.scatter(pts["x"], pts["y"], s=3)
    labelled = figures._label_genes(ax, pts, "x", "y", pts)
    texts = _texts(ax)
    assert [t.get_text() for t in texts] == labelled
    assert 0 < len(labelled) < len(pts)  # far too many for this axes: some are dropped
    assert labelled == [g for g in pts["gene"] if g in set(labelled)]  # survivors keep priority order
    assert labelled[0] == "Gene00"
    assert figures._overlapping_labels(ax, texts, []) == []
    plt.close(fig)


def test_label_column_stacks_by_y_without_overlap_or_returns_none_when_it_does_not_fit():
    fig, ax = plt.subplots(figsize=(3, 3))
    ax.set_xlim(-4, 1)
    ax.set_ylim(-2, 2)
    cluster = pd.DataFrame({"x": [-0.5, -0.4, -0.6, -0.45], "y": [-0.5, -0.7, -0.6, -0.4], "gene": list("ABCD")})
    texts = figures._label_column(ax, cluster, "x", "y")
    assert [t.get_text() for t in texts] == ["D", "A", "C", "B"]  # top to bottom follows the points' y
    assert figures._overlapping_labels(ax, texts, []) == []
    assert all(t.get_position()[0] < cluster["x"].min() for t in texts)

    ax2 = fig.add_axes((0.0, 0.0, 0.2, 0.2))
    ax2.set_xlim(-0.6, 1)
    assert figures._label_column(ax2, cluster.assign(gene="LongGeneName"), "x", "y") is None
    assert len(ax2.texts) == 0
    plt.close(fig)


def test_figure3_shows_resolved_as_no_longer_significant(tmp_path, captured):
    cats = ["persistent", "resolved", "late", "reversed", "below_detection_late", "below_detection_early"]
    tc = pd.DataFrame(
        {
            "gene": [f"G{i}" for i in range(12)],
            "contrast": "PCL_vs_Saline",
            "category": cats * 2,
            "log2FC_early": np.linspace(-2, 2, 12),
            "log2FC_late": np.linspace(-1, 1, 12),
        }
    )
    tc.to_csv(tmp_path / "fibroblast_1wk_vs_6wk.csv", index=False)
    figures.figure3(tmp_path, tmp_path)
    labels = [t.get_text() for t in captured[0].axes[0].get_legend().get_texts()]
    assert "No longer significant at 6 wk" in labels
    assert "Resolved" not in labels


def _figure2_inputs(res, n_down_mac: int) -> None:
    rng = np.random.default_rng(1)
    rows, sev = [], []
    for cell_type in ("Macrophage", "Fibroblast"):
        genes = [f"{cell_type[:3]}{i}" for i in range(300)]
        a = rng.normal(0, 0.3, len(genes))
        b = rng.normal(0, 0.3, len(genes))
        n_dn = n_down_mac if cell_type == "Macrophage" else 3
        a[:8], b[:8] = rng.uniform(-2, -0.8, 8), rng.uniform(0.6, 2, 8)  # up in both (x = -a)
        a[8 : 8 + n_dn], b[8 : 8 + n_dn] = rng.uniform(0.6, 0.9, n_dn), rng.uniform(-0.8, -0.5, n_dn)  # tight cluster
        if cell_type == "Macrophage":
            a[-1], b[-1] = 3.6, 0.1  # an outlier far left, as in the real data, leaves room for a label column
        for g, va, vb in zip(genes, a, b, strict=True):
            rows.append(("GSE175889", "ECM_vs_PCL", cell_type, g, va))
            rows.append(("GSE227908", "MechStim_vs_Standard", cell_type, g, vb))
        sev += [(cell_type, g, int(i < 8) * 2, int(8 <= i < 8 + n_dn) * 2) for i, g in enumerate(genes)]
    (res / "meta").mkdir(parents=True)
    pd.DataFrame(rows, columns=["study", "contrast", "cell_type", "gene", "log2FC"]).to_csv(
        res / "meta" / "meta_all_contrasts_long.csv", index=False
    )
    pd.DataFrame(sev, columns=["cell_type", "gene", "n_studies_up", "n_studies_down"]).to_csv(
        res / "meta" / "meta_severity_axis.csv", index=False
    )


def test_figure2_labels_genes_down_in_both_studies_without_overlap(tmp_path, captured):
    _figure2_inputs(tmp_path, n_down_mac=9)
    figures.figure2(tmp_path, tmp_path)
    for ax, prefix, n_down in zip(captured[0].axes, ("Mac", "Fib"), (9, 3), strict=True):
        texts = _texts(ax)
        down = {f"{prefix}{i}" for i in range(8, 8 + n_down)}
        assert down <= {t.get_text() for t in texts}
        stat = next(t for t in ax.texts if t.get_text().startswith("Spearman rho"))
        assert figures._overlapping_labels(ax, texts, [ax.get_legend(), stat]) == []
        assert _no_crossings(_leaders(ax))


def test_figure1_volcano_has_a_colour_key_outside_the_data(tmp_path, captured):
    rng = np.random.default_rng(2)
    progs = [(p, c) for p in figures.MAC_PROGRAMS for c in ("Saline", "PCL", "ECM")]
    pd.DataFrame(
        [("Macrophage_sorted", p, c, rng.normal(), rng.uniform()) for p, c in progs],
        columns=["dataset", "program", "condition", "mean_score", "frac_above_zero"],
    ).to_csv(tmp_path / "program_scores_by_condition.csv", index=False)
    n = 400
    pd.DataFrame(
        {
            "dataset": "Macrophage_sorted",
            "contrast": "ECM_vs_PCL",
            "gene": [f"G{i}" for i in range(n)],
            "log2FC": rng.normal(0, 1.2, n),
            "p_adj_BH": 10.0 ** -rng.uniform(0, 320, n),
        }
    ).to_csv(tmp_path / "DE_all_genes_all_datasets.csv", index=False)
    pd.DataFrame(
        {
            "cell_type": "Fibroblast",
            "contrast": ["PCL_vs_Saline", "ECM_vs_Saline"],
            "direction": ["up_in_PCL", "up_in_ECM"],
            "n_overlap": [5, 4],
            "pathway": "HALLMARK_HYPOXIA",
            "p_adj_BH": [1e-4, 1e-3],
        }
    ).to_csv(tmp_path / "pathway_enrichment_hallmark.csv", index=False)
    figures.figure1(tmp_path, tmp_path, padj=0.05, lfc=0.5)
    fig = captured[0]
    volcano = next(a for a in fig.axes if a.get_xlabel() == "log2 fold change, ECM vs PCL")
    legend = volcano.get_legend()
    assert [t.get_text() for t in legend.get_texts()] == ["Higher in ECM", "Higher in PCL", "Not significant"]
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    assert not legend.get_window_extent(renderer).overlaps(volcano.get_window_extent(renderer))
    texts = _texts(volcano)
    assert texts
    assert figures._overlapping_labels(volcano, texts, [legend]) == []


def test_figure1_volcano_colours_follow_the_sign_of_log2fc_and_the_key(tmp_path, captured):
    rng = np.random.default_rng(3)
    progs = [(p, c) for p in figures.MAC_PROGRAMS for c in ("Saline", "PCL", "ECM")]
    pd.DataFrame(
        [("Macrophage_sorted", p, c, rng.normal(), rng.uniform()) for p, c in progs],
        columns=["dataset", "program", "condition", "mean_score", "frac_above_zero"],
    ).to_csv(tmp_path / "program_scores_by_condition.csv", index=False)
    lfc = np.array([2.0, 1.5, -2.0, -1.2, 0.1, -0.1, 2.0, -2.0])
    padj = np.array([1e-10, 1e-5, 1e-10, 1e-4, 1e-10, 1e-10, 0.5, 0.5])
    pd.DataFrame(
        {
            "dataset": "Macrophage_sorted",
            "contrast": "ECM_vs_PCL",
            "gene": [f"G{i}" for i in range(len(lfc))],
            "log2FC": lfc,
            "p_adj_BH": padj,
        }
    ).to_csv(tmp_path / "DE_all_genes_all_datasets.csv", index=False)
    pd.DataFrame(
        {
            "cell_type": "Fibroblast",
            "contrast": ["PCL_vs_Saline"],
            "direction": ["up_in_PCL"],
            "n_overlap": [5],
            "pathway": "HALLMARK_HYPOXIA",
            "p_adj_BH": [1e-4],
        }
    ).to_csv(tmp_path / "pathway_enrichment_hallmark.csv", index=False)
    figures.figure1(tmp_path, tmp_path, padj=0.05, lfc=0.5)
    volcano = next(a for a in captured[0].axes if a.get_xlabel() == "log2 fold change, ECM vs PCL")
    legend = volcano.get_legend()
    handles = getattr(legend, "legend_handles", None) or legend.legendHandles
    key = {t.get_text(): to_rgb(h.get_markerfacecolor()) for t, h in zip(legend.get_texts(), handles, strict=True)}
    assert key["Higher in ECM"] == to_rgb(figures.CONDITION_COLORS["ECM"])  # positive log2FC = higher in ECM
    assert key["Higher in PCL"] == to_rgb(figures.CONDITION_COLORS["PCL"])
    points = [tuple(c[:3]) for c in volcano.collections[0].get_facecolors()]
    expected = ["Higher in ECM", "Higher in ECM", "Higher in PCL", "Higher in PCL"] + ["Not significant"] * 4
    assert points == [pytest.approx(key[e]) for e in expected]
