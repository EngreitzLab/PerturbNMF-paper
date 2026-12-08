"""Shared settings and drawing helpers of the ChromBPNet / TF-MoDISco / Fi-NeMo QC panels (Figure S7a-f).

The panels describe the TeloHAEC-CRISPRi run of analysis/chrombpnet_telohaec/pipeline (bias model trained on
the same pseudobulk, scE2G fragments and peaks, TeloHAEC-only compendium), the model behind every motif hit of
the P38 / NFI analyses.
"""

import os
import subprocess

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import interpn
from scipy.stats import gaussian_kde

from plot_style import use_arial

CONDITION = "crispri"  # pseudobulk name in the pipeline outputs
SAMPLE_LABEL = "TeloHAEC"  # x tick label of the single-sample bars
FOLDS = ["0", "1", "2", "3", "4"]
# export filter of pipeline step 12 (export_motif_hits_for_perturbnmf.py)
CWM_SIMILARITY_THRESHOLD = 0.8

BAR_COLOR = "lightgray"
LINKED_COLOR = (
    "#555555"  # as the ATAC peak track of the locus plots (nfi_locus_figure.py)
)
UNLINKED_COLOR = "#CCCCCC"
POS_COLOR = "#C0BFD9"
NEG_COLOR = "#454372"
SEED = 42


def apply_qc_style():
    """Project QC figure style: no top/right spines, 14 pt text, 300 dpi, transparent, editable Arial."""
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
        mpl.rcParams[key] = 14
    mpl.rcParams["figure.dpi"] = 100
    mpl.rcParams["savefig.dpi"] = 300
    mpl.rcParams["savefig.bbox"] = "tight"
    mpl.rcParams["savefig.transparent"] = True
    use_arial()


def save_panel(fig, data, out_dir, stem, save_plots=True):
    """Save PDF + PNG and the plotted values (<stem>_data.tsv) next to them."""
    if save_plots:
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(out_dir, f"{stem}.{ext}"))
        data.to_csv(os.path.join(out_dir, f"{stem}_data.tsv"), sep="\t", index=False)


def single_bar_axis(ax):
    """One bar at x = 0 labelled with the sample name."""
    ax.set_xticks([0])
    ax.set_xticklabels([SAMPLE_LABEL])
    ax.set_xlim(-0.6, 0.6)


def density_scatter(ax, x, y, bins=50):
    """Density-coloured scatter using 2D histogram interpolation."""
    data, xe, ye = np.histogram2d(x, y, bins=bins, density=True)
    z = interpn(
        (0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])),
        data,
        np.vstack([x, y]).T,
        method="splinef2d",
        bounds_error=False,
    )
    z = np.nan_to_num(z)
    idx = z.argsort()
    return ax.scatter(
        x[idx],
        y[idx],
        c=z[idx],
        s=3,
        alpha=0.7,
        linewidths=0,
        cmap="viridis",
        rasterized=True,
    )


def fragment_stats(path):
    """Number of fragments and of unique cell barcodes in a gzipped fragments file, in one pass."""
    cmd = f"zcat {path} | awk -F'\\t' '{{n++; c[$4]=1}} END {{print n, length(c)}}'"
    out = subprocess.run(
        cmd, shell=True, capture_output=True, text=True, check=True
    ).stdout
    n_frag, n_cells = map(int, out.split())
    return n_frag, n_cells


def half_violin(ax, xi, vals, color, rng, half_width=0.3, point_offset=0.12):
    """Half violin (left), IQR box with median (centre) and jittered points (right); returns the median."""
    if len(vals) >= 2:
        kde = gaussian_kde(vals)
        y_grid = np.linspace(vals.min(), vals.max(), 300)
        dens = kde(y_grid)
        dens = dens / dens.max() * half_width
        ax.fill_betweenx(y_grid, xi - dens, xi, alpha=0.6, color=color, lw=0)
        ax.plot(xi - dens, y_grid, color="black", lw=0.5)
    q25, q50, q75 = np.percentile(vals, [25, 50, 75])
    iqr = q75 - q25
    w_lo = max(vals.min(), q25 - 1.5 * iqr)
    w_hi = min(vals.max(), q75 + 1.5 * iqr)
    box_hw = 0.06
    ax.vlines(xi, w_lo, w_hi, color="black", lw=0.8, zorder=4)
    ax.add_patch(
        plt.Rectangle(
            (xi - box_hw, q25),
            2 * box_hw,
            iqr,
            facecolor="white",
            edgecolor="black",
            lw=1,
            zorder=5,
        )
    )
    ax.hlines(q50, xi - box_hw, xi + box_hw, color="black", lw=1.5, zorder=6)
    jitter = rng.uniform(point_offset, point_offset + 0.12, size=len(vals))
    ax.scatter(xi + jitter, vals, s=6, alpha=0.6, color="gray", linewidths=0, zorder=3)
    return q50
