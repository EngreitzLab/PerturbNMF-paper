# %% imports and parameters
"""Figure S7d: count (Pearson r) and profile (median JSD) performance on the test chromosomes of each fold.

model_metrics.tsv of pipeline step 04.1; bars = mean of the 5 folds, points = folds. The per-fold r recomputed
from the scatter tables of S7c is kept next to ChromBPNet's r as a check.
"""

import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from chrombpnet_qc import (
    BAR_COLOR,
    CONDITION,
    FOLDS,
    SEED,
    apply_qc_style,
    save_panel,
    single_bar_axis,
)
from paths import figures_dir
from telohaec_paths import PATHS

ANALYSIS = "FigureS7a_f_chrombpnet_qc"
STEM = "S7d_model_performance"
save_plots = True

apply_qc_style()
out_dir = figures_dir(ANALYSIS)
rng = np.random.default_rng(SEED)

# %% load and check
metrics = pd.read_csv(PATHS["full_model_metrics"], sep="\t")
metrics = metrics[metrics["dataset"] == CONDITION]
metrics = metrics.assign(fold=metrics["fold"].astype(str))[
    ["fold", "pearsonr", "spearmanr", "median_jsd"]
]
assert metrics["fold"].tolist() == FOLDS, "Missing folds in model_metrics.tsv"
fold_r, fold_n = {}, {}
for fold in FOLDS:
    d = pd.read_csv(PATHS[f"full_model_scatter_fold{fold}"], sep="\t").dropna()
    fold_r[fold] = pearsonr(d["obs_log_counts"], d["pred_log_counts"])[0]
    fold_n[fold] = len(d)
metrics["pearsonr_scatter"] = metrics["fold"].map(fold_r)
metrics["n_peaks"] = metrics["fold"].map(fold_n)
max_diff = (metrics["pearsonr"] - metrics["pearsonr_scatter"]).abs().max()
assert max_diff < 1e-6, f"Scatter tables disagree with model_metrics.tsv ({max_diff})"
print(metrics.to_string(index=False))

# %% plot
fig, axes = plt.subplots(1, 2, figsize=(5, 5))
for ax, col, ylabel, title in [
    (axes[0], "pearsonr", "Pearson's r", "Counts"),
    (axes[1], "median_jsd", "Median JSD", "Profile"),
]:
    vals = metrics[col].to_numpy()
    ax.bar([0], [vals.mean()], color=BAR_COLOR, width=0.6, zorder=2)
    ax.scatter(
        rng.uniform(-0.15, 0.15, size=len(vals)),
        vals,
        color="black",
        s=12,
        linewidths=0,
        zorder=5,
    )
    ax.text(
        0,
        vals.max() + 0.02,
        f"{vals.mean():.2f}",
        ha="center",
        va="bottom",
        fontsize=14,
    )
    single_bar_axis(ax)
    ax.set_ylim(0, 1)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
fig.suptitle(f"Test chromosomes; n = {len(FOLDS)} folds", y=1.0)
fig.tight_layout()
save_panel(fig, metrics, out_dir, STEM, save_plots)
plt.show()
