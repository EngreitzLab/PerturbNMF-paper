"""Program waterfalls: knockdown regulators of a program and enhancer motif families linked to it.

Used by the Figure 2h and 2i scripts (one regulator and one motif waterfall per drawn hypothesis).
Regulators: Stage 2 association of each perturbed gene with the program (Mann-Whitney U on program usage, Storey
q-values over all programs x targets, the adj_pval column). y = -log10 FDR (adj_pval), signed by the knockdown
log2FC (negative = knockdown lowers the program). Motifs: Pearson r between enhancer motif signal and program
loading over all genes, BH over all motif x program tests (step 01); y = -log10 FDR signed by r. Adjusted values tie, so points are ordered by
the signed adjusted value with ties broken by the signed raw value; ranks use the same order. Dashed lines mark
the threshold on each side that has significant points. The highlighted TF / motif gets a bold label.
"""

import os

import matplotlib as mpl
import numpy as np

from plot_style import use_arial

MINUS = "−"  # true minus sign, not a hyphen, in axis labels
THRESHOLD_LINE = {"color": "gray", "linestyle": "--", "linewidth": 0.8}
CATEGORY_COLORS = {"not significant": "#CCCCCC", "significant": "#555555"}
STYLE = {
    "point_size": 30,
    "font_size": 16,
    "panel_size": (5.2, 8),
    "box_aspect": 1 / 0.65,  # y axis length / x axis length
    "label_offset_pt": 16,  # horizontal distance from point to label
    "label_spacing_pt": 21,  # vertical space per label line
    # legend under the x axis label: the narrow panels leave no free corner inside the axes
    "legend_below": {
        "frameon": False,
        "loc": "upper left",
        "bbox_to_anchor": (-0.05, -0.09),
        "handletextpad": 0.2,
    },
}
REG_COLUMNS = [
    "x",
    "target_name",
    "log2FC",
    "pval",
    "adj_pval",
    "signed_log10p",
    "signed_log10_adj_p",
    "significant",
    "rank_lowering",
]
MOT_COLUMNS = [
    "x",
    "motif",
    "family",
    "pearson_r",
    "pval",
    "fdr",
    "signed_log10p",
    "signed_log10_fdr",
    "significant",
    "rank_by_r",
    "n_genes",
]


def apply_style(font_size=STYLE["font_size"]):
    """Project figure style: no top/right spines, one font size, 300 dpi, transparent, editable Arial."""
    mpl.rcParams["axes.spines.top"] = False
    mpl.rcParams["axes.spines.right"] = False
    for key in [
        "font.size",
        "axes.labelsize",
        "axes.titlesize",
        "xtick.labelsize",
        "ytick.labelsize",
        "legend.fontsize",
    ]:
        mpl.rcParams[key] = font_size
    mpl.rcParams["figure.dpi"] = 100
    mpl.rcParams["savefig.dpi"] = 300
    mpl.rcParams["savefig.bbox"] = "tight"
    mpl.rcParams["savefig.transparent"] = True
    use_arial()  # Arial, embedded as TrueType so text stays editable in Illustrator
    mpl.rcParams["text.color"] = "black"


def signed_log10(p, effect):
    """-log10 p signed by the direction of the effect."""
    assert ((p > 0) & (p <= 1)).all(), "p-values must be in (0, 1]"
    return -np.log10(p) * np.sign(effect)


def raw_signed_log10(p, effect):
    """Signed -log10 raw p, as stored in the source tables (p clipped at 1e-300)."""
    return -np.log10(p.clip(lower=1e-300)) * np.sign(effect)


def _colors(significant):
    return np.where(
        significant,
        CATEGORY_COLORS["significant"],
        CATEGORY_COLORS["not significant"],
    )


def regulator_table(regulators, highlight, significance):
    """Order, rank and label the perturbed genes; returns (table, bold label of the highlighted TF).

    regulators: one row per target with target_name, log2FC, pval, adj_pval (and signed_log10p, which is checked
    against pval and log2FC when present).
    """
    regulators = regulators.copy()
    assert regulators["target_name"].is_unique, "Duplicate perturbed genes"
    recomputed = raw_signed_log10(regulators["pval"], regulators["log2FC"])
    if "signed_log10p" in regulators:
        assert np.allclose(recomputed, regulators["signed_log10p"]), (
            "Regulator signed -log10 p does not match pval and log2FC"
        )
    else:  # stored values are kept when present so outputs match the source table exactly
        regulators["signed_log10p"] = recomputed
    regulators["signed_log10_adj_p"] = signed_log10(
        regulators["adj_pval"], regulators["log2FC"]
    )
    reg = regulators.sort_values(
        ["signed_log10_adj_p", "signed_log10p"], ascending=False
    ).reset_index(drop=True)
    reg["x"] = np.arange(len(reg))
    reg["y"] = reg["signed_log10_adj_p"]
    reg["significant"] = reg["adj_pval"] < significance
    reg["rank_lowering"] = len(reg) - reg["x"]  # 1 = strongest decrease
    reg["color"] = _colors(reg["significant"])
    hit = reg[reg["target_name"] == highlight]
    assert len(hit) == 1, f"{highlight} not among the perturbed genes"
    hit = hit.iloc[0]
    assert (reg["adj_pval"] == hit.adj_pval).sum() == 1, (
        f"{highlight} adj p is tied; its rank depends on the tie breaker"
    )
    label = f"{highlight}\nrank {hit.rank_lowering} of {len(reg):,}"
    reg["label"] = np.where(reg["target_name"] == highlight, label, reg["target_name"])
    print(
        f"{highlight}: log2FC {hit.log2FC:.2f}, p {hit.pval:.2g}, FDR {hit.adj_pval:.2g}, "
        f"rank {hit.rank_lowering} of {len(reg)} by signed -log10 FDR"
    )
    return reg, label


def motif_table(motifs, highlight, highlight_name, significance):
    """Order and label the motif families; returns (table, bold label of the highlighted motif).

    motifs: one row per motif with motif, pearson_r, pval, fdr, rank_by_r, n_genes.
    highlight_name: label text for the highlighted motif, e.g. "NFI (NFIB family)".
    """
    motifs = motifs.copy()
    assert motifs["motif"].is_unique, "Duplicate motifs"
    recomputed = raw_signed_log10(motifs["pval"], motifs["pearson_r"])
    if "signed_log10p" in motifs:
        assert np.allclose(recomputed, motifs["signed_log10p"]), (
            "Motif signed -log10 p does not match pval and r"
        )
    else:
        motifs["signed_log10p"] = recomputed
    motifs["signed_log10_fdr"] = signed_log10(motifs["fdr"], motifs["pearson_r"])
    mot = motifs.sort_values(["signed_log10_fdr", "signed_log10p"]).reset_index(
        drop=True
    )  # strongest at the right
    mot["x"] = np.arange(len(mot))
    mot["y"] = mot["signed_log10_fdr"]
    # the source rank (by r) must agree with the plotted order
    assert (mot["rank_by_r"].to_numpy() == np.arange(len(mot), 0, -1)).all(), (
        "rank_by_r does not match the order by signed -log10 FDR"
    )
    mot["family"] = mot["motif"].str.replace(r"_\d+$", "", regex=True)
    mot["significant"] = mot["fdr"] < significance
    mot["color"] = _colors(mot["significant"])
    hit = mot[mot["motif"] == highlight]
    assert len(hit) == 1, f"{highlight} not among the motifs"
    hit = hit.iloc[0]
    label = f"{highlight_name}\nrank {int(hit.rank_by_r)}"
    mot["label"] = np.where(mot["motif"] == highlight, label, mot["family"])
    print(
        f"{highlight}: r {hit.pearson_r:.3f}, FDR {hit.fdr:.2g}, rank {int(hit.rank_by_r)} of {len(mot)}"
    )
    return mot, label


def spread_positions(values, heights, mode="centre"):
    """Shift 1D positions apart so neighbouring labels of the given heights do not overlap.

    mode "centre" keeps the group centred on the original positions; "down" keeps the highest label at its
    point and pushes the others down (for groups next to the top of the axis); "up" keeps the lowest label at
    its point and pushes the others up (for groups next to the bottom of the axis).
    """
    order = np.argsort(values)
    original = np.asarray(values, dtype=float)[order]
    sizes = np.asarray(heights, dtype=float)[order]
    pos = original.copy()
    for i in range(1, len(pos)):
        pos[i] = max(pos[i], pos[i - 1] + (sizes[i - 1] + sizes[i]) / 2)
    if mode == "centre":
        pos += (original - pos).mean()  # re-centre on the original positions
    elif mode == "down":
        pos -= pos[-1] - original[-1]  # highest label stays at its point
    elif mode != "up":  # "up": the lowest label already stays at its point
        raise ValueError(f"Unknown mode: {mode}")
    out = np.empty_like(pos)
    out[order] = pos
    return out


def label_points(ax, points, side, bold=(), mode="centre", style=STYLE):
    """Label points with short connector lines; labels sit beside the points and are spread vertically.

    points: DataFrame with x, y, label. side: "left" or "right" of the points. Call after axis limits are set.
    """
    if points.empty:
        return
    ax.apply_aspect()  # box aspect is otherwise only applied at draw time
    to_pt = 72 / ax.figure.dpi
    display_y = ax.transData.transform(np.c_[points["x"], points["y"]])[:, 1] * to_pt
    n_lines = points["label"].str.count("\n").to_numpy() + 1
    target_y = spread_positions(display_y, n_lines * style["label_spacing_pt"], mode)
    dx = style["label_offset_pt"] if side == "right" else -style["label_offset_pt"]
    for (_, p), y_pt, t_pt in zip(points.iterrows(), display_y, target_y):
        ax.annotate(
            p["label"],
            (p["x"], p["y"]),
            xytext=(dx, t_pt - y_pt),
            textcoords="offset points",
            ha="left" if side == "right" else "right",
            va="center",
            fontsize=style["font_size"],
            color="black",
            fontweight="bold" if p["label"] in bold else "normal",
            # white box so the dashed threshold line does not run through the text
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.5},
            arrowprops={
                "arrowstyle": "-",
                "linewidth": 0.6,
                "color": "black",
                "shrinkA": 0,
                "shrinkB": 2,
            },
        )


def _legend(ax, significance, style):
    handles = [
        mpl.lines.Line2D(
            [], [], marker="o", linestyle="none", color=c, markersize=8, label=lab
        )
        for lab, c in [
            (f"FDR < {significance}", CATEGORY_COLORS["significant"]),
            ("not significant", CATEGORY_COLORS["not significant"]),
        ]
    ] + [mpl.lines.Line2D([], [], label=f"FDR = {significance}", **THRESHOLD_LINE)]
    ax.legend(handles=handles, **style["legend_below"])


def scatter_points(ax, d, significance, style=STYLE):
    """Scatter with significant points drawn on top; same size for every point."""
    order = d.sort_values("significant")
    ax.scatter(
        order["x"], order["y"], c=order["color"], s=style["point_size"], linewidth=0
    )
    ax.axhline(0, color="black", linewidth=0.6)
    threshold = -np.log10(significance)
    for side in [1, -1]:  # only on sides that have significant points
        if (d["significant"] & (np.sign(d["y"]) == side)).any():
            ax.axhline(side * threshold, **THRESHOLD_LINE)
    ax.set_xticks([])
    ax.set_box_aspect(style["box_aspect"])


def _side_labels(reg, side, bold_label, max_labels, extra_labels):
    """Significant points on one side; capped at the max_labels strongest plus the bold and extra genes."""
    d = reg[reg["significant"] & (np.sign(reg["y"]) == side)]
    if max_labels is None:
        return d
    keep = d["y"].abs().nlargest(max_labels).index
    return d[
        d.index.isin(keep)
        | (d["label"] == bold_label)
        | d["target_name"].isin(extra_labels)
    ]


def draw_regulator_panel(
    ax,
    reg,
    program,
    bold_label,
    significance,
    style=STYLE,
    max_labels_per_side=None,
    extra_labels=(),
):
    """Regulator waterfall: knockdowns raising the program labelled to the right, lowering ones to the left.

    max_labels_per_side=None labels every significant point; otherwise only the strongest ones, the highlighted
    TF and any extra_labels (significant genes only).
    """
    scatter_points(ax, reg, significance, style)
    ax.set_xlim(-0.04 * len(reg), 1.04 * len(reg))
    ax.set_xlabel("Perturbed genes,\nranked by effect")
    ax.set_ylabel(f"P{program} knockdown effect\n({MINUS}log10 FDR × sign of log2FC)")
    ax.set_title(f"Regulators of P{program}\n(n={len(reg):,})")
    _legend(ax, significance, style)
    for side, where, mode in [(1, "right", "down"), (-1, "left", "up")]:
        label_points(
            ax,
            _side_labels(reg, side, bold_label, max_labels_per_side, extra_labels),
            side=where,
            bold=(bold_label,),
            mode=mode,
            style=style,
        )


def draw_motif_panel(ax, mot, program, bold_label, n_top, significance, style=STYLE):
    """Motif family waterfall: the top n_top families and the highlighted one labelled left of their points."""
    scatter_points(ax, mot, significance, style)
    ax.set_xlim(-0.04 * len(mot), 1.04 * len(mot))
    ax.set_xlabel("Motif families,\nranked by correlation")
    ax.set_ylabel(
        f"Motif signal vs P{program} loading\n({MINUS}log10 FDR × sign of Pearson r)"
    )
    ax.set_title(f"Enhancer motifs linked to P{program}\n(n={len(mot)})")
    _legend(ax, significance, style)
    shown = mot[
        mot.index.isin(mot.nlargest(n_top, "y").index) | (mot["label"] == bold_label)
    ]
    label_points(ax, shown, side="left", bold=(bold_label,), style=style)


def save_figure(fig, data, path_stem, save_plots=True):
    """Save PDF + PNG and the plotted values next to them."""
    if save_plots:
        os.makedirs(os.path.dirname(path_stem), exist_ok=True)
        fig.savefig(path_stem + ".pdf")
        fig.savefig(path_stem + ".png")
        data.to_csv(path_stem + "_data.tsv", sep="\t", index=False)
