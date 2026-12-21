# %% imports and parameters
"""Figure S7e: TF-MoDISco seqlets of positive and negative patterns (counts head, fold-averaged contributions).

modisco_counts_results.h5 of pipeline step 08; number of patterns per sign in the legend.
"""

import os
import sys

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from chrombpnet_qc import (
    CONDITION,
    NEG_COLOR,
    POS_COLOR,
    apply_qc_style,
    save_panel,
    single_bar_axis,
)
from paths import figures_dir
from telohaec_paths import PATHS

ANALYSIS = "FigureS7a_f_chrombpnet_qc"
STEM = "S7e_modisco_seqlets"
save_plots = True

apply_qc_style()
out_dir = figures_dir(ANALYSIS)

# %% count
row = {"condition": CONDITION}
with h5py.File(PATHS["modisco_counts_h5"], "r") as f:
    for sign in ["pos", "neg"]:
        group = f.get(f"{sign}_patterns", {})
        row[f"n_{sign}_patterns"] = len(group)
        row[f"seqlets_{sign}"] = sum(
            int(np.asarray(group[p]["seqlets"]["n_seqlets"]).ravel()[0]) for p in group
        )
modisco_df = pd.DataFrame([row])
print(modisco_df.to_string(index=False))

# %% plot
pos, neg = row["seqlets_pos"], row["seqlets_neg"]
n_neg = row["n_neg_patterns"]
fig, ax = plt.subplots(figsize=(2.6, 5))
ax.bar(
    [0],
    [pos],
    color=POS_COLOR,
    width=0.6,
    label=f"Positive; {row['n_pos_patterns']} patterns",
)
ax.bar(
    [0],
    [neg],
    bottom=[pos],
    color=NEG_COLOR,
    width=0.6,
    label=f"Negative; {n_neg} pattern{'' if n_neg == 1 else 's'}",
)
ax.text(0, pos + neg, f"{pos + neg:,}", ha="center", va="bottom", fontsize=14)
single_bar_axis(ax)
ax.set_ylabel("TF-MoDISco seqlets")
ax.set_title("TF-MoDISco seqlets")
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.1), fontsize=14)
save_panel(fig, modisco_df, out_dir, STEM, save_plots)
plt.show()
