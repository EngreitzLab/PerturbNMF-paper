#%% imports & config
# Figure 2h.
# e8GPU (torch-cNMF, tol 1e-8) K=60, dt 2.0: waterfall of perturbed genes for program 38
# (= dt 0.2 P34). Remake of the "Regulators of P34" panel on the dt 2.0 U-test results.
# y = -log10(FDR) * sign(log2FC); program_name is 1-indexed in the input.

import sys
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")   # comment out if you want an interactive backend
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
from paths import RESULT_E8GPU, figures_dir

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]

ANALYSIS = "Figure2h_p38_regulators_waterfall"
PROGRAM = 38
FDR = 0.05
CONTROLS = ["safe-targeting", "negative-control"]
BOLD = ["NFIB"]
OUT_DIR = figures_dir(ANALYSIS)
IN_FILE = os.path.join(RESULT_E8GPU, "Evaluation", "60_2_0",
                       "60_perturbation_association_results_EC.txt")


#%% load + score
df = pd.read_csv(IN_FILE, sep="\t")
df = df[(df["program_name"].astype(str) == str(PROGRAM)) & ~df["target_name"].isin(CONTROLS)].copy()
df["score"] = -np.log10(df["adj_pval"]) * np.sign(df["log2FC"])
df = df.sort_values("score", ascending=False).reset_index(drop=True)
df["rank"] = np.arange(1, len(df) + 1)
df["significant"] = df["adj_pval"] < FDR
hits = df[df["significant"]]
print(f"P{PROGRAM}: {len(df)} targets, {len(hits)} with FDR < {FDR}")
print(hits[["target_name", "log2FC", "pval", "adj_pval", "score", "rank"]].to_string(index=False))
df.rename(columns={"adj_pval": "FDR"})[["target_name", "log2FC", "pval", "FDR", "score", "rank", "significant"]] \
    .to_csv(os.path.join(OUT_DIR, f"p{PROGRAM}_regulators_waterfall_data.tsv"), sep="\t", index=False)


#%% label positions: keep each label near its point, push apart to a minimum gap
def spread(ys, gap, descending):
    """ys sorted in label order; returns label ys separated by >= gap."""
    out = []
    for y in ys:
        if out and (out[-1] - y < gap if descending else y - out[-1] < gap):
            y = out[-1] - gap if descending else out[-1] + gap
        out.append(y)
    return out


#%% plot
fig, ax = plt.subplots(figsize=(4.4, 6))
ns = df[~df["significant"]]
ax.scatter(ns["rank"], ns["score"], s=14, c="#cccccc", lw=0, zorder=2)
ax.scatter(hits["rank"], hits["score"], s=18, c="#555555", lw=0, zorder=3)
ax.axhline(0, ls="--", c="grey", lw=0.8, zorder=1)

n = len(df)
ymin, ymax = df["score"].min(), df["score"].max()
gap = 0.07 * (ymax - ymin)
pos = hits[hits["score"] > 0].sort_values("score", ascending=False)
neg = hits[hits["score"] < 0].sort_values("score", ascending=True)
for sub, descending, dx, ha in [(pos, True, 0.06 * n, "left"), (neg, False, -0.06 * n, "right")]:
    for (_, r), ly in zip(sub.iterrows(), spread(list(sub["score"]), gap, descending)):
        ax.annotate(r["target_name"], xy=(r["rank"], r["score"]),
                    xytext=(r["rank"] + dx, ly), ha=ha, va="center", fontsize=12,
                    fontweight="bold" if r["target_name"] in BOLD else "normal",
                    arrowprops=dict(arrowstyle="-", color="black", lw=0.7, shrinkA=0, shrinkB=2))

ax.set_xlim(-0.03 * n, 1.03 * n)
ax.set_xticks([])
for s in ["top", "right"]:
    ax.spines[s].set_visible(False)
ax.tick_params(axis="y", labelsize=11)
ax.set_xlabel("Perturbed genes, ranked", fontsize=14)
ax.set_ylabel(f"P{PROGRAM} knockdown effect\n(−log10 FDR × sign of log2FC)", fontsize=14)
ax.set_title(f"Regulators of P{PROGRAM}", fontsize=15)
handles = [Line2D([], [], marker="o", ls="", color="#555555", ms=7, label=f"FDR < {FDR}"),
           Line2D([], [], marker="o", ls="", color="#cccccc", ms=7, label="not significant")]
ax.legend(handles=handles, loc="upper right", frameon=False, fontsize=11, handletextpad=0.2)
fig.tight_layout()
for ext in ["pdf", "png", "svg"]:
    fig.savefig(os.path.join(OUT_DIR, f"p{PROGRAM}_regulators_waterfall.{ext}"), dpi=300)
print("saved to", OUT_DIR)
