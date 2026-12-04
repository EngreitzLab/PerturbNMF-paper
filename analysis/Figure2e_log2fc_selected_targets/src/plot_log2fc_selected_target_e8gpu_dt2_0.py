#!/usr/bin/env python
"""
Figure 2e.
"log2FC of selected target perturbations across programs" heatmap, e8 GPU cNMF run,
density threshold 2.0 (cNMF_60_2_0.h5mu).

dt 2.0 version of
    analysis/perturbation_effect_size/src/clustermap/plot_log2fc_selected_target_e8gpu.py
(dt 0.2, programs 22/36/19/28/26/23). dt 2.0 renumbers programs, so the columns differ.

Rows  = manually curated endothelial / CCM-pathway perturbation targets,
        grouped exactly as in the original figure.
Cols  = e8 GPU dt 2.0 programs 39, 22, 30, 27, 23, 17 (display order).
Value = log2FC of program usage in perturbed vs reference cells, from the e8 run's own
        dt 2.0 perturbation association results (Mann-Whitney U test output).

Data source:
    .../Result/073126_2kG_torch_e8_64/Evaluation/60_2_0/60_perturbation_association_results_EC.txt
    columns: target_name  program_name  ref_mean  test_mean  log2FC  stat  pval  adj_pval
    program_name is 1-indexed.

Program correspondence (annotation only -- the plotted values are GPU): each GPU program's
best-cosine / best-Pearson match, see
analysis/102726_3000cpu_vs_e8gpu_top300_pearson/figures/cpu_dt2_0_vs_gpu_dt2_0/selected/
    e8 GPU dt 2.0  ->  3000CPU (080726_2kG_sk_60_coverge_recompiled, dt 2.0)
        17 -> 20, 30 -> 17 (weak, r = 0.70), 39 -> 36, 27 -> 28, 22 -> 23, 23 -> 21
(Before 2026-11-23 this listed 22 -> 21 and 23 -> 23, which had the 22/23 partners swapped.)

Note: TLNRD1 is stored under its former gene symbol MESDC1 in this dataset, so it is
looked up as MESDC1 but displayed as TLNRD1.

Conda env: NMF_Benchmarking. Do NOT run on the login node -- use the companion
run_plot_log2fc_selected_target.sbatch.

Interactive-friendly (#%% cell markers).
"""
#%% imports & config
import sys
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

# Repo paths: walk up to the repo root (the dir holding config/paths.yaml).
_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
from paths import RESULT_E8GPU, figures_dir

# Illustrator-editable text, matching the sibling scripts in this directory
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["svg.fonttype"] = "none"

ASSOC = os.path.join(RESULT_E8GPU,
                     "Evaluation/60_2_0/60_perturbation_association_results_EC.txt")
OUTDIR = figures_dir("Figure2e_log2fc_selected_targets")

# Columns, in display order. PROGRAMS are e8 GPU dt 2.0 programs; CPU_PROGRAMS are the
# 3000CPU dt 2.0 programs they correspond to.
PROGRAMS     = [39, 22, 30, 27, 23, 17]     # e8 GPU dt 2.0 programs (plotted)
CPU_PROGRAMS = [36, 23, 17, 28, 21, 20]     # 3000CPU counterparts (annotation only)

# Row groups (top -> bottom), mirroring the original figure layout.
# Each tuple: (display_label, lookup_name_in_file, bold?)
GROUPS = [
    [("CDH5",     "CDH5",     False),
     ("CTNNB1",   "CTNNB1",   False),
     ("CTNNA1",   "CTNNA1",   False),
     ("ITGB1BP1", "ITGB1BP1", False),
     ("HEG1",     "HEG1",     False)],

    [("KRIT1",    "KRIT1",    False),
     ("CCM2",     "CCM2",     True),
     ("TLNRD1",   "MESDC1",   True)],   # TLNRD1 == former symbol MESDC1

    [("CDC42",    "CDC42",    False),
     ("RHOA",     "RHOA",     False)],

    [("HMGCR",    "HMGCR",    False)],

    [("MAP2K5",   "MAP2K5",   False),
     ("MAPK7",    "MAPK7",    False),
     ("KLF4",     "KLF4",     False),
     ("SP1",      "SP1",      False)],
]

#%% load & pivot
df = pd.read_csv(ASSOC, sep="\t")
df["program_name"] = df["program_name"].astype(int)
sub = df[df["program_name"].isin(PROGRAMS)]
mat = sub.pivot_table(index="target_name", columns="program_name", values="log2FC")

print("program correspondence (display order):")
print("  e8 GPU   3000CPU")
for p, c in zip(PROGRAMS, CPU_PROGRAMS):
    print(f"  {p:>6}   {c:>7}")

#%% build plot matrix with spacer rows between groups
tick_labels = []        # (disp, bold) at gene rows, None at spacer rows
row_matrix = []
for gi, group in enumerate(GROUPS):
    if gi > 0:                              # spacer row before every group but first
        row_matrix.append([np.nan] * len(PROGRAMS))
        tick_labels.append(None)
    for disp, lookup, bold in group:
        if lookup in mat.index:
            vals = [mat.loc[lookup, p] if p in mat.columns else np.nan
                    for p in PROGRAMS]
        else:
            print(f"WARNING: {disp} ({lookup}) not found in data -> blank row")
            vals = [np.nan] * len(PROGRAMS)
        row_matrix.append(vals)
        tick_labels.append((disp, bold))

M = np.array(row_matrix, dtype=float)
Mmask = np.ma.masked_invalid(M)

#%% color scaling (symmetric, red = positive / blue = negative)
vmax = np.nanmax(np.abs(M))
vmax = np.ceil(vmax * 10) / 10          # round up to 0.1
norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
cmap = plt.get_cmap("RdBu_r").copy()
cmap.set_bad("white")                   # spacer rows -> white

#%% draw
nrows, ncols = M.shape
fig, ax = plt.subplots(figsize=(0.45 * ncols + 1.0, 0.28 * nrows + 1.2))

# pcolormesh with y flipped so first group is on top
mesh = ax.pcolormesh(Mmask, cmap=cmap, norm=norm,
                     edgecolors="white", linewidth=1.2)
ax.set_aspect("equal")
ax.invert_yaxis()

# y ticks: only at gene rows
yt, ytl = [], []
for i, tl in enumerate(tick_labels):
    if tl is not None:
        yt.append(i + 0.5)
        ytl.append(tl)
ax.set_yticks(yt)
ax.set_yticklabels([t[0] for t in ytl])
for lbl, (name, bold) in zip(ax.get_yticklabels(), ytl):
    lbl.set_style("italic")
    lbl.set_fontsize(9)
    if bold:
        lbl.set_fontweight("bold")

# x ticks: e8 program on top line, corresponding 3000CPU program underneath.
# aspect="equal" pins the column pitch to the (small) cell width, so the second line has
# to stay very short -- "(cpu 15)" overruns the cell and collides with its neighbours.
# Hence the bare "(15)", spelled out in the axis label instead.
ax.set_xticks(np.arange(ncols) + 0.5)
xtl = ax.set_xticklabels([f"{p}\n({c})" for p, c in zip(PROGRAMS, CPU_PROGRAMS)],
                         fontsize=8)
for lbl in xtl:
    lbl.set_linespacing(1.5)
ax.set_xlabel("Program (e8 GPU run, dt 2.0)\n(n) = matched 3000CPU program",
              fontsize=9, labelpad=8)

# cosmetics
ax.tick_params(length=0)
for spine in ax.spines.values():
    spine.set_visible(False)
ax.xaxis.set_ticks_position("bottom")
ax.yaxis.set_ticks_position("left")

# colorbar
cbar = fig.colorbar(mesh, ax=ax, fraction=0.06, pad=0.04, shrink=0.5)
cbar.set_label("log2FC (e8 GPU)", fontsize=8)
cbar.ax.tick_params(labelsize=7)
cbar.outline.set_visible(False)

fig.tight_layout()

#%% save
os.makedirs(OUTDIR, exist_ok=True)
stem = "log2fc_selected_target_e8gpu_dt2_0_p" + "_".join(str(p) for p in PROGRAMS)
png = os.path.join(OUTDIR, stem + ".png")
pdf = os.path.join(OUTDIR, stem + ".pdf")
svg = os.path.join(OUTDIR, stem + ".svg")
csv = os.path.join(OUTDIR, stem + ".csv")
fig.savefig(png, dpi=300, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")
fig.savefig(svg, bbox_inches="tight")

# export the underlying values (display labels, real rows only); column names carry the
# e8 <-> 3000CPU correspondence so it survives into the data file
out = pd.DataFrame(
    [row for row, tl in zip(M.tolist(), tick_labels) if tl is not None],
    index=[t[0] for t in tick_labels if t is not None],
    columns=[f"e8_p{p}_3000cpu_p{c}" for p, c in zip(PROGRAMS, CPU_PROGRAMS)],
)
out.index.name = "target"
out.to_csv(csv)

print("vmax =", vmax)
print(out.round(3))
print("Saved:", png)
print("Saved:", pdf)
print("Saved:", svg)
print("Saved:", csv)

# %%
