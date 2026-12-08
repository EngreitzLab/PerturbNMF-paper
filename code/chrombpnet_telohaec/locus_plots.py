"""Track-drawing helpers for locus figures: signal, scE2G arcs, intervals, gene models, dynseq and motif logos."""

import gzip
import re

import logomaker
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Arc, Rectangle

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def reverse_complement(seq):
    """Reverse complement of a DNA string."""
    return seq.translate(COMPLEMENT)[::-1]


def bin_bigwig(bigwig, chrom, start, end, n_bins, stat="mean"):
    """Binned bigWig summary over [start, end) as a DataFrame (start, end, value); empty bins are 0."""
    edges = np.linspace(start, end, n_bins + 1).astype(int)
    values = bigwig.stats(chrom, start, end, type=stat, nBins=n_bins, exact=True)
    values = np.array([0.0 if v is None else v for v in values])
    return pd.DataFrame({"start": edges[:-1], "end": edges[1:], "value": values})


def load_gene_models(
    gtf_gz, chrom, start, end, gene_types=("protein_coding",), extra_transcripts=()
):
    """Ensembl-canonical transcripts (plus any listed extra transcripts) and their exons in a window.

    Streams a GENCODE GTF.gz. extra_transcripts are Ensembl transcript IDs without version (e.g.
    "ENST00000228938"). Returns (transcripts, exons) DataFrames with columns chrom, start, end, strand, gene,
    transcript_id, canonical (0-based starts).
    """
    extra = set(extra_transcripts)
    transcripts, exons = [], []
    with gzip.open(gtf_gz, "rt") as f:
        for line in f:
            if not line.startswith(chrom + "\t"):
                continue
            x = line.split("\t")
            if x[2] not in ("transcript", "exon"):
                continue
            transcript_id = re.search(r'transcript_id "([^".]+)', x[8]).group(1)
            canonical = 'tag "Ensembl_canonical"' in x[8]
            if not canonical and transcript_id not in extra:
                continue
            s, e = int(x[3]) - 1, int(x[4])
            if e < start or s > end:
                continue
            gene_type = re.search(r'gene_type "([^"]+)"', x[8]).group(1)
            if gene_type not in gene_types:
                continue
            row = {
                "chrom": chrom,
                "start": s,
                "end": e,
                "strand": x[6],
                "gene": re.search(r'gene_name "([^"]+)"', x[8]).group(1),
                "transcript_id": transcript_id,
                "canonical": canonical,
            }
            (transcripts if x[2] == "transcript" else exons).append(row)
    transcripts, exons = pd.DataFrame(transcripts), pd.DataFrame(exons)
    missing = extra - set(transcripts.get("transcript_id", []))
    assert not missing, f"Extra transcripts not found in the window: {sorted(missing)}"
    return transcripts, exons


def draw_signal(ax, bins, color, label, ylim=None):
    """Filled step signal from a (start, end, value) table."""
    x = np.c_[bins["start"], bins["end"]].ravel()
    y = np.repeat(bins["value"].values, 2)
    ax.fill_between(x, 0, y, color=color, linewidth=0)
    ax.set_ylabel(label, rotation=0, ha="right", va="center")
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.spines["bottom"].set_visible(False)
    ax.set_xticks([])


def draw_arcs(
    ax,
    anchor,
    links,
    cmap,
    norm,
    linewidth=1.0,
    max_height=1.0,
    min_height_fraction=0.15,
):
    """Arcs from a TSS anchor to each linked element midpoint, colored by link score.

    Height scales with distance; short links get at least min_height_fraction x max_height so that proximal
    elements stay visible. All arcs share one line width. links needs columns element_mid and score.
    """
    span = max(abs(links["element_mid"] - anchor).max(), 1)
    for r in links.sort_values("score").itertuples():  # strongest drawn on top
        width = abs(r.element_mid - anchor)
        center = (r.element_mid + anchor) / 2
        height = 2 * max_height * max(width / span, min_height_fraction)
        ax.add_patch(
            Arc(
                (center, 0),
                width,
                height,
                theta1=0,
                theta2=180,
                color=cmap(norm(r.score)),
                linewidth=linewidth,
            )
        )
    ax.set_ylim(0, max_height * 1.05)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.set_xticks([])


def truncated_cmap(name, low=0.3, high=1.0, n=256):
    """Colormap restricted to [low, high] of a named matplotlib colormap (drops the near-white end)."""
    base = plt.get_cmap(name)
    return mcolors.LinearSegmentedColormap.from_list(
        f"{name}_{low}_{high}", base(np.linspace(low, high, n))
    )


# Colorblind-safe colors (Okabe-Ito and Tol) with WCAG contrast >= 3:1 on white, most distinct first.
# Yellow, orange, sky blue and olive are excluded because they are hard to see on white.
HIGH_CONTRAST = [
    "#0072B2",
    "#009E73",
    "#882255",
    "#332288",
    "#8C510A",
    "#AA4499",
    "#117733",
]
MIN_CONTRAST_ON_WHITE = 3.0
# Base letters for dynseq and motif logos; all >= 3:1 contrast on white (checked below)
BASE_COLORS = {"A": "#009E73", "C": "#0072B2", "G": "#000000", "T": "#B86E00"}


def contrast_on_white(color):
    """WCAG 2 contrast ratio of a color against white (1 to 21)."""
    channels = [
        v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4
        for v in mcolors.to_rgb(color)
    ]
    luminance = 0.2126 * channels[0] + 0.7152 * channels[1] + 0.0722 * channels[2]
    return 1.05 / (luminance + 0.05)


def motif_family_colors(families_ranked, fixed=None, palette=HIGH_CONTRAST):
    """Map motif families to colors: fixed ones first, then palette colors in rank order.

    Families beyond the palette are not in the returned dict (callers draw them in a neutral color).
    """
    colors = dict(fixed or {})
    low = [
        c
        for c in list(palette) + list(colors.values())
        if contrast_on_white(c) < MIN_CONTRAST_ON_WHITE
    ]
    assert not low, f"Colors below {MIN_CONTRAST_ON_WHITE}:1 contrast on white: {low}"
    free = [c for c in palette if c not in colors.values()]
    for family in families_ranked:
        if family not in colors and free:
            colors[family] = free.pop(0)
    return colors


def assign_label_lanes(intervals, labels, xlim, chars_per_axis=110, pad_chars=2):
    """Greedy lane index per interval so that text labels, estimated at a fixed width per character, do not overlap."""
    bp_per_char = (xlim[1] - xlim[0]) / chars_per_axis
    lane_ends, lanes = [], []
    for r in intervals.sort_values("start").itertuples():
        mid = (r.start + r.end) / 2
        half = (len(str(getattr(r, labels))) + pad_chars) * bp_per_char / 2
        left, right = min(r.start, mid - half), max(r.end, mid + half)
        for i, lane_end in enumerate(lane_ends):
            if left > lane_end:
                lane_ends[i] = right
                lanes.append((r.Index, i))
                break
        else:
            lane_ends.append(right)
            lanes.append((r.Index, len(lane_ends) - 1))
    return pd.Series(dict(lanes)).reindex(intervals.index)


def draw_intervals(
    ax, intervals, colors, height=0.6, labels=None, label_size=7, xlim=None
):
    """Boxes for intervals (start, end, group), drawn in non-overlapping lanes when labels are given.

    With labels, xlim (the axis range in bp) is needed to estimate label widths.
    """
    if labels is not None:
        assert xlim is not None, "xlim is required to place labels"
        lanes = assign_label_lanes(intervals, labels, xlim)
    else:
        lanes = pd.Series(0, index=intervals.index)
    lane_step = height + 1.3 if labels is not None else 1
    for r in intervals.itertuples():
        y = 0.5 + lanes[r.Index] * lane_step
        ax.add_patch(
            Rectangle(
                (r.start, y - height / 2),
                r.end - r.start,
                height,
                facecolor=colors[r.group],
                edgecolor="black",
                linewidth=0.3,
                zorder=2,
            )
        )
        if labels is not None:
            ax.text(
                (r.start + r.end) / 2,
                y + height / 2 + 0.05,
                getattr(r, labels),
                ha="center",
                va="bottom",
                fontsize=label_size,
            )
    n_lanes = int(lanes.max()) + 1 if len(lanes) else 1
    ax.set_ylim(
        0, 0.5 + (n_lanes - 1) * lane_step + (1.1 if labels is not None else 0.5)
    )
    ax.set_yticks([])
    for side in ["left", "bottom"]:
        ax.spines[side].set_visible(False)
    ax.set_xticks([])


def assign_gene_rows(transcripts, xlim, chars_per_axis=110, pad_chars=2):
    """Row index per transcript_id: canonical models share rows unless they (or their names) overlap; each
    non-canonical transcript gets its own row below the canonical ones."""
    span = xlim[1] - xlim[0]
    bp_per_char = span / chars_per_axis
    canon = transcripts[transcripts["canonical"]].copy()
    canon["vis_start"] = canon["start"].clip(lower=xlim[0])
    canon["vis_end"] = canon["end"].clip(upper=xlim[1])
    rows, lane_ends = {}, []
    for t in canon.sort_values("vis_start").itertuples():
        mid = (t.vis_start + t.vis_end) / 2
        half = (len(t.gene) + pad_chars) * bp_per_char / 2
        left, right = min(t.vis_start, mid - half), max(t.vis_end, mid + half)
        for i, end in enumerate(lane_ends):
            if left > end:
                lane_ends[i] = right
                rows[t.transcript_id] = i
                break
        else:
            lane_ends.append(right)
            rows[t.transcript_id] = len(lane_ends) - 1
    n_canonical_rows = max(len(lane_ends), 1)
    for i, tid in enumerate(
        transcripts.loc[~transcripts["canonical"], "transcript_id"]
    ):
        rows[tid] = n_canonical_rows + i
    return pd.Series(rows)


def draw_genes(
    ax,
    transcripts,
    exons,
    highlight=None,
    highlight_color="black",
    other_color="gray",
    min_exon_bp=0,
    exon_height=0.28,
    n_arrows=None,
    fontsize=8,
    arrow_size=3,
):
    """Gene models: transcript line with strand chevrons, exon boxes and a name below.

    Canonical transcripts share rows unless they or their names overlap (assign_gene_rows); non-canonical
    transcripts get their own rows below, labelled with gene and transcript ID. Exons narrower than min_exon_bp are drawn min_exon_bp wide (centred) so
    they stay visible in wide windows. Chevrons are spaced about every 4% of the axis range unless n_arrows
    is given. Set the axis x-limits before calling.
    """
    xlim = ax.get_xlim()
    axis_span = xlim[1] - xlim[0]
    row_step = 1.0
    gene_rows = assign_gene_rows(transcripts, xlim)
    for t in transcripts.itertuples():
        y = 0.5 - row_step * gene_rows[t.transcript_id]
        color = highlight_color if t.gene == highlight else other_color
        ax.plot([t.start, t.end], [y, y], color=color, linewidth=0.8)
        visible_start, visible_end = max(t.start, xlim[0]), min(t.end, xlim[1])
        count = n_arrows or max(
            1, int((visible_end - visible_start) / (0.04 * axis_span))
        )
        marker = "<" if t.strand == "-" else ">"
        positions = np.linspace(visible_start, visible_end, count + 2)[1:-1]
        ax.plot(
            positions,
            np.full(len(positions), y),
            linestyle="none",
            marker=marker,
            markersize=arrow_size,
            color=color,
            markeredgewidth=0,
        )
        for e in exons[exons["transcript_id"] == t.transcript_id].itertuples():
            width = max(e.end - e.start, min_exon_bp)
            left = (e.start + e.end) / 2 - width / 2
            ax.add_patch(
                Rectangle(
                    (left, y - exon_height / 2),
                    width,
                    exon_height,
                    color=color,
                    linewidth=0,
                    zorder=3,
                )
            )
        label = t.gene if t.canonical else f"{t.gene} ({t.transcript_id})"
        ax.text(
            (visible_start + visible_end) / 2,
            y - exon_height / 2 - 0.12,
            label,
            ha="center",
            va="top",
            fontsize=fontsize if t.canonical else fontsize * 7 / 8,
            color=color,
            style="italic",
        )
    ax.set_ylim(0.5 - row_step * (gene_rows.max() if len(gene_rows) else 0) - 0.8, 1)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)


def one_hot(seq):
    """One-hot DataFrame (positions x ACGT) for a DNA string; N rows are all zero."""
    seq = seq.upper()
    return pd.DataFrame(
        [[1.0 if b == base else 0.0 for base in BASES] for b in seq],
        columns=list(BASES),
    )


def draw_dynseq(ax, seq, contrib, start, color_scheme=None):
    """Bases scaled by per-base contribution (dynseq), x positions in genome coordinates."""
    matrix = one_hot(seq).mul(contrib, axis=0)
    matrix.index = np.arange(start, start + len(seq))
    logomaker.Logo(
        matrix,
        ax=ax,
        color_scheme=color_scheme or BASE_COLORS,
        flip_below=False,
        font_name="Arial",
    )
    ax.axhline(0, color="gray", linewidth=0.4)


def pfm_information(pfm):
    """Information-content matrix (bits) of a probability matrix with ACGT columns."""
    return logomaker.transform_matrix(
        pfm, from_type="probability", to_type="information"
    )


def best_pfm_placement(
    pfm, seq, seq_start, strand, overlap_start, overlap_end, pseudocount=0.01
):
    """Best log-odds placement of a PFM on one strand of seq, among placements overlapping a target interval.

    Background is uniform. Returns dict with genome start of the placement, its score and strand.
    """
    log_odds = np.log2((pfm.values + pseudocount) / (1 + 4 * pseudocount) / 0.25)
    width = len(pfm)
    best = None
    for offset in range(len(seq) - width + 1):
        g_start = seq_start + offset
        if g_start + width <= overlap_start or g_start >= overlap_end:
            continue
        window = seq[offset : offset + width].upper()
        if strand == "-":
            window = reverse_complement(window)
        if any(b not in BASES for b in window):
            continue
        score = sum(log_odds[i, BASES.index(b)] for i, b in enumerate(window))
        if best is None or score > best["score"]:
            best = {
                "start": g_start,
                "end": g_start + width,
                "score": score,
                "strand": strand,
            }
    return best


def read_meme_motif(meme_file, name):
    """Probability matrix (positions x ACGT) for one motif of a MEME text file."""
    rows, inside = [], False
    with open(meme_file) as f:
        for line in f:
            if line.startswith("MOTIF "):
                if inside:
                    break
                inside = line.split()[1] == name
                continue
            if inside and line.strip() and line.strip()[0].isdigit():
                rows.append([float(v) for v in line.split()])
            elif inside and rows and not line.strip():
                break
    if not rows:
        raise ValueError(f"Motif {name} not found in {meme_file}")
    return pd.DataFrame(rows, columns=list(BASES))
