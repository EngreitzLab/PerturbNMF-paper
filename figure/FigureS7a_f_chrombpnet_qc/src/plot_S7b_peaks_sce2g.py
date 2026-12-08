# %% imports and parameters
"""Figure S7b: input peaks of ChromBPNet / Fi-NeMo split by overlap with scE2G-linked elements.

Peaks = pipeline step 01 peak set (scE2G candidate regions without blacklist). Linked = overlaps (>= 1 bp,
pybedtools) an element of the igvf10 TeloHAEC-CRISPRi scE2G links (threshold 0.177, any gene); linked peaks are
further split into enhancer (linked as a non-self-promoter element to >= 1 gene) and promoter-only in the data.
"""

import os
import shutil
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pybedtools

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from chrombpnet_qc import (
    LINKED_COLOR,
    UNLINKED_COLOR,
    apply_qc_style,
    save_panel,
    single_bar_axis,
)
from locus_tracks import load_sce2g_links
from paths import figures_dir
from telohaec_paths import PATHS

ANALYSIS = "FigureS7a_f_chrombpnet_qc"
STEM = "S7b_peaks_sce2g"
save_plots = True

apply_qc_style()
out_dir = figures_dir(ANALYSIS)
# bedtools of the running environment (its bin/ is not on PATH when the env's python is called directly)
bedtools = shutil.which("bedtools") or os.path.join(
    os.path.dirname(sys.executable), "bedtools"
)
assert os.path.exists(bedtools), "bedtools not found"
pybedtools.helpers.set_bedtools_path(os.path.dirname(bedtools))
if os.environ.get("TMPDIR"):
    pybedtools.helpers.set_tempdir(os.environ["TMPDIR"])

# %% overlap
peaks = pd.read_csv(PATHS["peaks"], sep="\t", header=None, usecols=[0, 1, 2]).set_axis(
    ["chrom", "start", "end"], axis=1
)
assert not peaks.duplicated().any(), "Duplicate peaks"
links = load_sce2g_links(PATHS["sce2g"])
elements = links[["ElementChr", "ElementStart", "ElementEnd"]].copy()
elements["is_enhancer"] = (~links["isSelfPromoter"].astype(bool)).astype(int)
# per element: enhancer if linked as a non-self-promoter element to >= 1 gene
elements = (
    elements.groupby(["ElementChr", "ElementStart", "ElementEnd"], as_index=False)[
        "is_enhancer"
    ]
    .max()
    .sort_values(["ElementChr", "ElementStart"])
)
peak_bt = pybedtools.BedTool.from_dataframe(
    peaks.assign(peak_index=np.arange(len(peaks)))
).sort()
element_bt = pybedtools.BedTool.from_dataframe(elements)
overlap = peak_bt.intersect(element_bt, wa=True, wb=True).to_dataframe(
    disable_auto_names=True, header=None
)
overlap_enh = overlap.groupby(3)[
    7
].max()  # peak_index -> any overlapping enhancer element
peaks["sce2g_linked"] = np.isin(np.arange(len(peaks)), overlap_enh.index)
peaks["sce2g_class"] = "not linked"
peaks.loc[overlap_enh.index[overlap_enh == 0], "sce2g_class"] = "promoter only"
peaks.loc[overlap_enh.index[overlap_enh == 1], "sce2g_class"] = "enhancer"
n_elements_with_peak = len(element_bt.intersect(peak_bt, u=True))
pybedtools.cleanup()

n_peaks = len(peaks)
n_linked = int(peaks["sce2g_linked"].sum())
class_counts = peaks["sce2g_class"].value_counts()
summary = pd.Series(
    {
        "n_peaks": n_peaks,
        "n_sce2g_linked": n_linked,
        "n_linked_enhancer": int(class_counts.get("enhancer", 0)),
        "n_linked_promoter_only": int(class_counts.get("promoter only", 0)),
        "n_not_linked": n_peaks - n_linked,
        "frac_sce2g_linked": n_linked / n_peaks,
        "n_sce2g_elements": len(elements),
        "frac_elements_overlapping_peak": n_elements_with_peak / len(elements),
    }
)
print(summary.to_string())

# %% plot
fig, ax = plt.subplots(figsize=(2.6, 5))
ax.bar([0], [n_linked], color=LINKED_COLOR, width=0.6, label="scE2G-linked")
ax.bar(
    [0],
    [n_peaks - n_linked],
    bottom=[n_linked],
    color=UNLINKED_COLOR,
    width=0.6,
    label="Not linked",
)
for y, n, color in [
    (n_linked / 2, n_linked, "white"),
    (n_linked + (n_peaks - n_linked) / 2, n_peaks - n_linked, "black"),
]:
    ax.text(
        0,
        y,
        f"{n:,}\n({100 * n / n_peaks:.0f}%)",
        ha="center",
        va="center",
        fontsize=14,
        color=color,
    )
single_bar_axis(ax)
ax.set_ylabel("ATAC peaks")
ax.set_title(f"Input peaks\nn = {n_peaks:,}")
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.1), fontsize=14)
save_panel(
    fig,
    peaks[["chrom", "start", "end", "sce2g_linked", "sce2g_class"]],
    out_dir,
    STEM,
    save_plots,
)
plt.show()
