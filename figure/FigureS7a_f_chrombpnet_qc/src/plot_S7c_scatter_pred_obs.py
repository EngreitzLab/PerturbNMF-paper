# %% imports and parameters
"""Figure S7c: predicted vs observed log counts in peaks on the test chromosomes, 5 folds pooled.

Per-fold scatter tables of pipeline step 04.1 (bias-free ChromBPNet model of each fold on its own test
chromosomes). Both axes are ln(counts + 1) over the 1,000 bp output window (the counts-head target); dashed line
y = x; Pearson r over all pooled peaks.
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
    FOLDS,
    SAMPLE_LABEL,
    apply_qc_style,
    density_scatter,
    save_panel,
)
from paths import figures_dir
from telohaec_paths import PATHS

ANALYSIS = "FigureS7a_f_chrombpnet_qc"
STEM = "S7c_scatter_pred_obs"
save_plots = True

apply_qc_style()
out_dir = figures_dir(ANALYSIS)

# %% load
rows = []
for fold in FOLDS:
    df = pd.read_csv(PATHS[f"full_model_scatter_fold{fold}"], sep="\t")
    n_na = int(df.isna().any(axis=1).sum())
    if n_na:
        print(f"fold {fold}: dropping {n_na} peaks with missing values")
    rows.append(df.dropna().assign(fold=fold))
scatter_df = pd.concat(rows, ignore_index=True)
scatter_df = scatter_df[["fold"] + [c for c in scatter_df.columns if c != "fold"]]
obs = scatter_df["obs_log_counts"].to_numpy()
pred = scatter_df["pred_log_counts"].to_numpy()
r_pooled = pearsonr(obs, pred)[0]
print(f"r = {r_pooled:.3f}, n = {len(scatter_df):,} peaks")

# %% plot
fig, ax = plt.subplots(figsize=(5.5, 5))
sc = density_scatter(ax, obs, pred)
lo, hi = np.floor(min(obs.min(), pred.min())), np.ceil(max(obs.max(), pred.max()))
lim = (
    lo - 0.5,
    hi,
)  # padding so peaks with 0 observed counts are not hidden by the axis line
ax.plot(lim, lim, color="gray", linestyle="--", linewidth=1, zorder=0)
ax.set_xlim(lim)
ax.set_ylim(lim)
ticks = np.arange(lo, hi + 0.1, 2)
ax.set_xticks(ticks)
ax.set_yticks(ticks)
ax.set_aspect("equal")
ax.set_xlabel("Observed ln(counts + 1)")
ax.set_ylabel("Predicted ln(counts + 1)")
ax.set_title(f"{SAMPLE_LABEL}, test chromosomes; {len(FOLDS)} folds")
ax.text(  # lower right, below the diagonal, where there are no points
    0.97,
    0.03,
    f"r = {r_pooled:.3f}\nn = {len(scatter_df):,} peaks\n{int((obs == 0).sum())} with 0 observed\ncounts",
    transform=ax.transAxes,
    ha="right",
    va="bottom",
    fontsize=14,
)
cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
cb.set_label("Density", fontsize=14)
cb.ax.tick_params(labelsize=14)
fig.tight_layout()
save_panel(fig, scatter_df, out_dir, STEM, save_plots)
plt.show()
