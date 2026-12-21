"""Motif locus figure (NFI by default; layout of the MGP panel k example), drawn from files written by
nfi_locus_data.py. The motif name (meta motif_family) is used in all track and site labels.

Top, from top to bottom: genomic coordinates (Mb axis), gene models, scE2G arcs from the gene TSS colored by
score, ATAC peaks (all peaks of the ChromBPNet peak set; scE2G-linked elements dark grey on top), ATAC, ChromBPNet contribution, FiNeMo hits colored by motif family, NFI sites (site
numbers over each NFI-bearing element with n = number of NFI sites in that element).
Bottom: one column per NFI site with the per-base contribution (dynseq) on the reference (+) strand; the dashed box
marks the site. Contribution y-axes are shared across sites. Site titles give the strand of the site's strongest
FiNeMo call ((+) or (-)), its pattern, and mark sites in the gene's self-promoter element. Last row: the trimmed
compendium CWM of each pattern behind the sites, drawn once in the pattern's own (+) orientation; a (-) site matches
its reverse complement.
"""

import os

import logomaker
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from locus_plots import (
    BASE_COLORS,
    assign_gene_rows,
    assign_label_lanes,
    draw_arcs,
    draw_dynseq,
    draw_genes,
    draw_signal,
    motif_family_colors,
    truncated_cmap,
)
from nfi_locus_data import load_nfi_locus
from plot_style import gene_label


def plot_nfi_locus(
    data_dir,
    gene,
    stem,
    plots_path,
    max_site_columns=4,
    font_size=16,
    link_cmap="Purples",
    link_score_range=(0.177, 1.0),
    element_color="#555555",
    peak_color="#CCCCCC",
    motif_color="#D55E00",
    other_family_color="#CCCCCC",
    signal_color="gray",
    highlight_color="#EEEEEE",
    save_plots=True,
):
    """Draw and save one gene's NFI locus figure from prepared data; returns the figure path stem."""
    d = load_nfi_locus(data_dir, gene)
    meta = d["meta"]
    chrom, gene_tss = meta["chrom"], meta["gene_tss"]
    locus_start, locus_end = meta["locus_start"], meta["locus_end"]
    motif_family = meta["motif_family"]
    hits = d["hits"].copy()
    if "motif_labels" in meta:
        # the chosen labels form the highlighted family; other labels of the same family keep their own color
        chosen = hits["motif_label"].isin(meta["motif_labels"])
        hits.loc[~chosen & (hits["motif_family"] == motif_family), "motif_family"] = (
            f"{motif_family} (other)"
        )
        hits.loc[chosen, "motif_family"] = motif_family
    links_all, sites = d["links"], d["sites"]
    links = links_all[links_all["shown"]].copy()
    shown_tx, shown_ex = d["transcripts"], d["exons"]
    overview_atac, overview_contrib = d["atac"], d["contrib"]
    zooms = []
    for s in sites.itertuples():
        b = d["zoom_bases"][d["zoom_bases"]["site"] == s.site].sort_values("position")
        zooms.append(
            {
                "site": s.site,
                "zoom_start": int(b["position"].iloc[0]),
                "zoom_end": int(b["position"].iloc[-1]) + 1,
                "seq": "".join(b["base"]),
                "contrib": b["contribution"].to_numpy(),
                "cwm_pattern": s.cwm_pattern,
                "strand": s.strand,
                "is_self_promoter": bool(s.is_self_promoter),
            }
        )
    pattern_cwms = {
        p: g.sort_values("position").set_index("position")[list("ACGT")]
        for p, g in d["pattern_cwm"].groupby("pattern")
    }
    assert set(pattern_cwms) == {z["cwm_pattern"] for z in zooms}, (
        "pattern_cwm.tsv does not match the site patterns"
    )
    os.makedirs(plots_path, exist_ok=True)
    scale = font_size / 10

    ranked = (
        hits.groupby("motif_family")["hit_importance"]
        .sum()
        .sort_values(ascending=False)
        .index
    )
    family_colors = motif_family_colors(ranked, fixed={motif_family: motif_color})
    hits["color"] = hits["motif_family"].map(family_colors).fillna(other_family_color)
    cmap = truncated_cmap(link_cmap)
    norm = mpl.colors.Normalize(*link_score_range)
    assert links["Score"].between(*link_score_range).all(), (
        "scE2G scores outside the color range"
    )

    # Mb tick labels need 3 decimals in narrow windows, or neighbouring ticks round to the same label
    mb_decimals = 3 if locus_end - locus_start < 150_000 else 2

    # NFI site labels per element: site numbers, then n = number of NFI sites in the element
    by_element = sites.groupby("element")["site"].apply(sorted)
    label_rows = (
        links[links["ElementName"].isin(by_element.index)]
        .rename(columns={"ElementStart": "start", "ElementEnd": "end"})
        .assign(
            label=lambda d: d["ElementName"].map(
                lambda e: (
                    ",".join(map(str, by_element[e])) + f"\nn={len(by_element[e])}"
                )
            )
        )
    )
    assert label_rows["ElementName"].is_unique, (
        f"A {motif_family} element is listed twice"
    )
    assert len(label_rows) == len(by_element), (
        f"{motif_family} sites in elements that are not shown"
    )
    # lane widths from the longer of the two label lines
    label_rows["width_label"] = label_rows["label"].map(
        lambda t: max(t.split("\n"), key=len)
    )
    lanes = assign_label_lanes(
        label_rows, "width_label", (locus_start, locus_end), chars_per_axis=80
    )
    n_label_lanes = int(lanes.max()) + 1
    label_step = 1.0  # two text lines per lane

    # Layout
    n_sites = len(sites)
    n_cols = min(n_sites, max_site_columns)
    n_site_rows = int(np.ceil(n_sites / n_cols))
    n_gene_rows = int(assign_gene_rows(shown_tx, (locus_start, locus_end)).max()) + 1
    top_rows = [
        ("title", 0.15),
        ("gap_ticks", 0.75),  # Mb axis label and tick labels sit above the axis line
        ("coords", 0.02),
        ("genes", 0.55 + 0.4 * n_gene_rows),
        ("arcs", 1.2),
        ("elements", 0.35),
        ("gap_elements", 0.12),
        ("atac", 0.8),
        ("gap_signal", 0.12),
        ("contrib", 0.8),
        ("hits", 0.45),
        ("site_labels", 0.55 * n_label_lanes),
        ("gap_sites", 0.4),
    ]
    site_block = [0.6, 0.95, 0.55]  # title (2 lines), dynseq, ticks
    cwm_block = [
        0.45,
        0.85,
        0.3,
    ]  # title, compendium CWM (once per pattern), position ticks
    n_patterns = len(pattern_cwms)
    assert n_patterns <= n_cols, f"{n_patterns} patterns do not fit {n_cols} columns"
    heights = [h for _, h in top_rows] + site_block * n_site_rows + cwm_block
    fig = plt.figure(figsize=(7.5 * scale, sum(heights) * 0.75 * scale))
    grid = fig.add_gridspec(
        len(heights), n_cols, height_ratios=heights, hspace=0.12, wspace=0.25
    )
    ax = {name: fig.add_subplot(grid[i, :]) for i, (name, _) in enumerate(top_rows)}
    for name in ["title", "gap_ticks", "gap_elements", "gap_signal", "gap_sites"]:
        ax[name].axis("off")

    gene_label(
        ax["title"],
        (0, 0),
        gene,
        " locus",
        prefix=f"{chrom}, ",
        xycoords="axes fraction",
        box_alignment=(0, 0),
        fontsize=font_size,
    )
    draw_signal(ax["atac"], overview_atac, signal_color, "ATAC")
    draw_signal(
        ax["contrib"], overview_contrib, signal_color, "ChromBPNet\ncontribution"
    )
    for name in [
        "atac",
        "contrib",
    ]:  # two y ticks, so stacked signal tracks never share a label position
        ax[name].yaxis.set_major_locator(mpl.ticker.MaxNLocator(2))
    # Mb axis at the top of the overview (top spine, ticks and label only)
    ax["coords"].set_yticks([])
    ax["coords"].spines["left"].set_visible(False)
    ax["coords"].spines["bottom"].set_visible(False)
    ax["coords"].spines["top"].set_visible(True)
    ax["coords"].xaxis.tick_top()
    ax["coords"].xaxis.set_label_position("top")
    ax["coords"].xaxis.set_major_locator(mpl.ticker.MaxNLocator(6))
    ax["coords"].xaxis.set_major_formatter(
        mpl.ticker.FuncFormatter(lambda x, _: f"{x / 1e6:.{mb_decimals}f}")
    )
    ax["coords"].set_xlabel(f"{chrom} (Mb)", fontsize=font_size * 0.85)
    draw_arcs(
        ax["arcs"], gene_tss, links.rename(columns={"Score": "score"}), cmap, norm
    )
    ax["arcs"].set_ylabel("scE2G links", rotation=0, ha="right", va="center")
    cax = ax["arcs"].inset_axes([1.02, 0.1, 0.015, 0.8])
    cbar = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cbar.set_label("scE2G score", fontsize=font_size * 0.85)
    cax.tick_params(labelsize=font_size * 0.85)
    # all ATAC peaks (light grey), then the scE2G-linked elements (dark grey) on top. No outlines, and a minimum
    # drawn width, so sub-pixel peaks in wide windows keep their fill color
    peaks = d["peaks"]
    min_bp = 0.002 * (locus_end - locus_start)
    boxes = [(r.start, r.end, peak_color) for r in peaks.itertuples()] + [
        (r.ElementStart, r.ElementEnd, element_color) for r in links.itertuples()
    ]
    for start, end, color in boxes:
        width = max(end - start, min_bp)
        mid = (start + end) / 2
        ax["elements"].add_patch(
            mpl.patches.Rectangle(
                (mid - width / 2, 0.2),
                width,
                0.6,
                facecolor=color,
                linewidth=0,
                zorder=2,
            )
        )
    ax["elements"].set_ylim(0, 1)
    ax["elements"].set_yticks([])
    ax["elements"].set_xticks([])
    for side in ["left", "bottom"]:
        ax["elements"].spines[side].set_visible(False)
    ax["elements"].set_ylabel("ATAC peaks", rotation=0, ha="right", va="center")
    ax["elements"].legend(
        handles=[
            mpl.patches.Patch(color=element_color, label="scE2G-linked"),
            mpl.patches.Patch(color=peak_color, label="not linked"),
        ],
        fontsize=font_size * 0.7,
        frameon=False,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        ncol=2,
        handlelength=1,
        columnspacing=0.8,
    )
    order = hits.assign(
        rank=np.select(
            [hits["motif_family"] == motif_family, hits["color"] != other_family_color],
            [2, 1],
            0,
        )
    )
    for h in order.sort_values("rank").itertuples():
        ax["hits"].axvline(h.start, ymin=0.15, ymax=0.85, color=h.color, linewidth=1.2)
    ax["hits"].set_yticks([])
    ax["hits"].set_xticks([])
    for side in ["left", "bottom"]:
        ax["hits"].spines[side].set_visible(False)
    ax["hits"].set_ylabel("FiNeMo hits", rotation=0, ha="right", va="center")
    shown_families = [f for f in family_colors if f in set(hits["motif_family"])]
    ax["hits"].legend(
        handles=[
            mpl.patches.Patch(
                color=family_colors[f], label="unnamed pattern" if f == "cluster" else f
            )
            for f in shown_families
        ]
        + [mpl.patches.Patch(color=other_family_color, label="other")],
        fontsize=font_size * 0.7,
        frameon=False,
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        ncol=2,
        handlelength=1,
        columnspacing=0.8,
    )
    # site numbers and per-element n over their elements, in lanes so they do not overlap
    for r in label_rows.itertuples():
        ax["site_labels"].text(
            (r.start + r.end) / 2,
            0.1 + label_step * lanes[r.Index],
            r.label,
            ha="center",
            va="bottom",
            fontsize=font_size * 0.75,
            color=motif_color,
            linespacing=1.0,
        )
    ax["site_labels"].set_ylim(0, 0.1 + label_step * n_label_lanes)
    ax["site_labels"].axis("off")
    ax["site_labels"].text(
        -0.01,
        0.5,
        f"{motif_family} sites",
        transform=ax["site_labels"].transAxes,
        ha="right",
        va="center",
        fontsize=font_size,
    )
    ax["genes"].set_xlim(locus_start, locus_end)
    draw_genes(
        ax["genes"],
        shown_tx,
        shown_ex,
        highlight=gene,
        min_exon_bp=0.002 * (locus_end - locus_start),
        fontsize=font_size * 0.85,
        arrow_size=3 * scale,
    )
    ax["genes"].set_xticks([])
    ax["genes"].spines["bottom"].set_visible(False)
    ax["genes"].text(
        -0.05,  # clear of gene names that extend past the left edge
        0.5,
        "Genes",
        transform=ax["genes"].transAxes,
        ha="right",
        va="center",
        fontsize=font_size,
    )
    for name in [
        "genes",
        "arcs",
        "elements",
        "atac",
        "contrib",
        "hits",
        "site_labels",
        "coords",
    ]:
        ax[name].set_xlim(locus_start, locus_end)
        if name == "coords":  # axis line only, no shading
            continue
        for el in links[links["has_nfi"]].itertuples():
            ax[name].axvspan(
                el.ElementStart,
                el.ElementEnd,
                color=highlight_color,
                linewidth=0,
                zorder=0,
            )

    # NFI site zooms, shared y-scale
    ymax = max(max(z["contrib"].max(), 0) for z in zooms) * 1.1
    ymin = min(min(z["contrib"].min(), 0) for z in zooms) * 1.1
    base = len(top_rows)
    for k, z in enumerate(zooms):
        row, col = divmod(k, n_cols)
        r0 = base + len(site_block) * row
        t_ax = fig.add_subplot(grid[r0, col])
        d_ax = fig.add_subplot(grid[r0 + 1, col])
        s = sites[sites["site"] == z["site"]].iloc[0]
        t_ax.axis("off")
        # two lines so long notes fit the column: site number and strand, then pattern (+ promoter)
        strand = "\u2212" if z["strand"] == "-" else "+"
        note = z["cwm_pattern"].replace("cluster_", "pattern ") + (
            ", promoter" if z["is_self_promoter"] else ""
        )
        t_ax.text(
            0.5,
            0.45,
            f"{motif_family} site {z['site']} ({strand})",
            ha="center",
            va="bottom",
            fontsize=font_size,
            transform=t_ax.transAxes,
        )
        t_ax.text(
            0.5,
            0.0,
            f"({note})",
            ha="center",
            va="bottom",
            fontsize=font_size * 0.75,
            transform=t_ax.transAxes,
        )
        draw_dynseq(d_ax, z["seq"], z["contrib"], z["zoom_start"])
        d_ax.set_ylim(ymin, ymax)
        d_ax.set_xlim(z["zoom_start"] - 0.5, z["zoom_end"] - 0.5)
        d_ax.add_patch(
            mpl.patches.Rectangle(
                (s.start - 0.5, ymin),
                s.end - s.start,
                ymax - ymin,
                facecolor="none",
                edgecolor="black",
                linewidth=0.6,
                linestyle="--",
            )
        )
        d_ax.set_xticks([s.start])  # one tick, the site start, so labels never collide
        d_ax.xaxis.set_major_formatter(
            mpl.ticker.FuncFormatter(lambda x, _: f"{x:,.0f}")
        )
        d_ax.tick_params(labelsize=font_size * 0.7)
        if col == 0:
            d_ax.set_ylabel(
                "ChromBPNet\ncontribution", rotation=0, ha="right", va="center"
            )
        else:
            d_ax.set_yticklabels([])

    # Compendium CWM of each pattern behind the sites, once, (+) orientation, shared y-scale
    cwm_max = (
        max(c.clip(lower=0).sum(axis=1).max() for c in pattern_cwms.values()) * 1.1
    )
    cwm_min = (
        min(c.clip(upper=0).sum(axis=1).min() for c in pattern_cwms.values()) * 1.1
    )
    r0 = base + len(site_block) * n_site_rows
    for col, (pattern, cwm) in enumerate(pattern_cwms.items()):
        t_ax = fig.add_subplot(grid[r0, col])
        p_ax = fig.add_subplot(grid[r0 + 1, col])
        t_ax.axis("off")
        n_sites_pattern = sum(z["cwm_pattern"] == pattern for z in zooms)
        t_ax.text(
            0.5,
            0.0,
            f"{pattern.replace('cluster_', 'pattern ')} (+), n={n_sites_pattern} sites",
            ha="center",
            va="bottom",
            fontsize=font_size * 0.75,
            transform=t_ax.transAxes,
        )
        logomaker.Logo(
            cwm,
            ax=p_ax,
            color_scheme=BASE_COLORS,
            font_name="Arial",
            flip_below=False,
        )
        p_ax.axhline(0, color="gray", linewidth=0.4)
        p_ax.set_ylim(cwm_min, cwm_max)
        p_ax.set_xticks([])
        p_ax.tick_params(axis="y", labelsize=font_size * 0.7)
        if col == 0:
            p_ax.set_ylabel(
                f"Compendium\n{motif_family} CWM",
                rotation=0,
                ha="right",
                va="center",
                fontsize=font_size * 0.85,
            )
        else:
            p_ax.set_yticklabels([])

    # Save the figure and the plotted values
    plot_rows = [
        peaks[["start", "end"]]
        .assign(value=peaks["linked"].astype(int))
        .assign(track="atac_peak_linked"),
        overview_atac.assign(track="atac_mean"),
        overview_contrib.assign(track="contribution_binned_max"),
        links[["ElementStart", "ElementEnd", "Score"]]
        .rename(
            columns={"ElementStart": "start", "ElementEnd": "end", "Score": "value"}
        )
        .assign(track="sce2g_link_score"),
        hits[["start", "end", "hit_importance", "motif_label"]]
        .rename(columns={"hit_importance": "value", "motif_label": "label"})
        .assign(track="finemo_hit_importance"),
    ]
    for z in zooms:
        pos = np.arange(z["zoom_start"], z["zoom_end"])
        plot_rows.append(
            pd.DataFrame(
                {
                    "start": pos,
                    "end": pos + 1,
                    "value": z["contrib"],
                    "label": list(z["seq"]),
                    "track": f"site{z['site']}_contribution",
                }
            )
        )
    for pattern, cwm in pattern_cwms.items():
        plot_rows.append(
            cwm.rename_axis("start")
            .reset_index()
            .melt(id_vars="start", var_name="label", value_name="value")
            .assign(
                end=lambda x: x["start"] + 1, track=f"{pattern}_compendium_cwm_plus"
            )
        )
    plot_data = pd.concat(plot_rows, ignore_index=True)
    plot_data.insert(0, "chrom", chrom)
    path = os.path.join(plots_path, stem)
    if save_plots:
        fig.savefig(path + ".pdf")
        fig.savefig(path + ".png")
        plot_data.to_csv(path + "_data.tsv", sep="\t", index=False)
    plt.close(fig)  # called once per gene in a loop
    return path
