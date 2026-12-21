# %% imports and parameters
"""Figure S7a: sequencing depth of the TeloHAEC-CRISPRi ATAC pseudobulk used to train ChromBPNet.

ATAC fragments and cells (unique barcodes) in the staged scE2G fragment file (pipeline step 00). Counting reads the
whole file (about 8 min); the counts are then reused from the panel's _data.tsv unless RECOUNT is True.
"""

import os
import sys

import matplotlib.pyplot as plt
import pandas as pd

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from chrombpnet_qc import (
    BAR_COLOR,
    CONDITION,
    apply_qc_style,
    fragment_stats,
    save_panel,
    single_bar_axis,
)
from paths import figures_dir
from telohaec_paths import PATHS

ANALYSIS = "FigureS7a_f_chrombpnet_qc"
STEM = "S7a_atac_fragments"
RECOUNT = False
save_plots = True

apply_qc_style()
out_dir = figures_dir(ANALYSIS)
cache = os.path.join(out_dir, f"{STEM}_data.tsv")

# %% count
if os.path.exists(cache) and not RECOUNT:
    frag_df = pd.read_csv(cache, sep="\t")
    assert frag_df["condition"].tolist() == [CONDITION], "Stale fragment counts"
else:
    n_frag, n_cells = fragment_stats(PATHS["chrombpnet_fragments"])
    frag_df = pd.DataFrame(
        [{"condition": CONDITION, "n_fragments": n_frag, "n_cells": n_cells}]
    )
    frag_df["fragments_per_cell"] = frag_df["n_fragments"] / frag_df["n_cells"]
print(frag_df.to_string(index=False))
n_frag = int(frag_df["n_fragments"].iloc[0])
n_cells = int(frag_df["n_cells"].iloc[0])

# %% plot
fig, ax = plt.subplots(figsize=(2.6, 5))
ax.bar([0], [n_frag / 1e6], color=BAR_COLOR, width=0.6)
ax.text(0, n_frag / 1e6, f"{n_frag / 1e6:.0f}M", ha="center", va="bottom", fontsize=14)
single_bar_axis(ax)
ax.set_ylabel("ATAC fragments ($10^6$)")
ax.set_title(f"Sequencing depth\nn = {n_cells:,} cells")
fig.tight_layout()
save_panel(fig, frag_df, out_dir, STEM, save_plots)
plt.show()
