"""Bar plot of a program's top genes by loading, marked by motif sites in scE2G-linked enhancers.

Used by the Figure 2j script (all drawn hypotheses). Bars = gene spectra score; dark grey = >= 1 linked enhancer with
a site of the motif, light grey = none; text n = distinct sites in linked enhancers; title = the top genes and a
caller-supplied line with the program-level motif test.
"""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from plot_style import gene_label

COLOR_WITH = "#555555"  # dark grey, as for significant waterfall points
COLOR_WITHOUT = "#CCCCCC"


def plot_top_gene_bar(
    shown,
    test_text,
    program,
    motif_name,
    tag,
    path_stem,
    font_size=16,
    fig_size=(5.2, 8),
    box_aspect=1 / 0.65,
    save_plots=True,
):
    """Draw and save the bar plot (pdf, png, svg + _data.tsv); returns the plotted table.

    shown: top genes table (p<program>_rank, p<program>_loading, n_enhancer_<tag>_sites, has_enhancer_<tag>).
    test_text: title line(s) under "Top n P<program> genes", e.g. the program-level motif test.
    """
    rank_col, loading_col = f"p{program}_rank", f"p{program}_loading"
    sites_col, flag_col = f"n_enhancer_{tag}_sites", f"has_enhancer_{tag}"
    shown = shown.copy()
    assert (shown[rank_col] == np.arange(1, len(shown) + 1)).all(), (
        f"Gene table is not the top genes by P{program} loading"
    )
    assert (shown[flag_col] == (shown[sites_col] > 0)).all(), (
        f"{flag_col} does not match the enhancer site counts"
    )
    with_label = f"{motif_name} site in a linked enhancer"
    without_label = f"no enhancer {motif_name} site"
    category_colors = {with_label: COLOR_WITH, without_label: COLOR_WITHOUT}
    shown["category"] = np.where(shown[flag_col], with_label, without_label)

    fig, ax = plt.subplots(1, 1, figsize=fig_size)
    values = shown[loading_col] * 1e3
    y = np.arange(len(shown))
    ax.barh(y, values, height=0.7, color=shown["category"].map(category_colors))
    ax.set_yticks(y)
    # gene symbol in italic, digits included
    ax.set_yticklabels([])
    for yi, g in enumerate(shown["gene"]):
        gene_label(
            ax,
            (-0.03, yi),
            g,
            xycoords=ax.get_yaxis_transform(),
            box_alignment=(1, 0.5),
        )
    ax.set_ylim(len(shown) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, values.max() * 1.3)
    for yi, (v, n) in enumerate(zip(values, shown[sites_col])):
        ax.text(
            v + values.max() * 0.02,
            yi,
            f"n={n}",
            va="center",
            fontsize=font_size,
        )
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(f"P{program} gene spectra\nscore (x10$^{{-3}}$)")
    ax.set_title(f"Top {len(shown)} P{program} genes\n{test_text}", loc="left")
    ax.legend(
        handles=[
            mpl.patches.Patch(color=c, label=lab) for lab, c in category_colors.items()
        ],
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(-0.05, -0.16),
        handlelength=1,
    )
    ax.set_box_aspect(box_aspect)
    if save_plots:
        for ext in ["pdf", "png", "svg"]:
            fig.savefig(f"{path_stem}.{ext}")
        shown.to_csv(f"{path_stem}_data.tsv", sep="\t", index=False)
    return shown
