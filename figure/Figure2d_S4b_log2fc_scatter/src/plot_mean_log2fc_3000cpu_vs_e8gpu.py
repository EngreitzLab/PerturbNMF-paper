#%%
"""
Figure 2d (6 selected programs) and Supp. Fig. 4b (all 60 programs).
Panel-d style scatter from h5mu cell loadings, dt 2.0:
  x = 3000CPU  (080726_2kG_sk_60_coverge_recompiled, cNMF_60_2_0.h5mu)
  y = e8GPU    (073126_2kG_torch_e8_64,              cNMF_60_2_0.h5mu)

One dot per regulator = mean log2FC of program usage, averaged over
  (a) all 60 programs of each run, and
  (b) 6 selected GPU dt2.0 programs [17,39,30,27,23,22] (chosen by the user), each
      paired with its best-cosine 3000CPU dt2.0 program.

log2FC definition is the same as
analysis/perturbation_effect_size/src/clustermap/compute_log2fc_e8gpu_oldcpu.py:
row-normalized usage, pooled 'negative-control' reference, eps 1e-9, >=10 test cells.

Environment: NMF_Benchmarking. Run via run_plot_mean_log2fc.sbatch.
"""
import os
import sys

import h5py
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from scipy import sparse
from scipy.stats import pearsonr, spearmanr

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"

try:
    from adjustText import adjust_text
    HAVE_ADJUSTTEXT = True
except ImportError:
    HAVE_ADJUSTTEXT = False

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
from paths import RESULT_E8GPU, RESULT_SK_CPU_CONVERGE, figures_dir

GPU_H5MU = os.path.join(RESULT_E8GPU, "Inference/adata/cNMF_60_2_0.h5mu")
CPU_H5MU = os.path.join(RESULT_SK_CPU_CONVERGE, "Inference/adata/cNMF_60_2_0.h5mu")
SPECTRA = "Inference/Inference.spectra.k_60.dt_{}.consensus.txt"
OUTDIR = figures_dir("Figure2d_S4b_log2fc_scatter")

REFERENCE_TARGETS = ["negative-control"]
EPS = 1e-9
MIN_TEST_CELLS = 10
N_PROGRAMS = 60

SELECTED_GPU_DT20 = [17, 39, 30, 27, 23, 22]

GROUPS = [
    [("CDH5", "CDH5"), ("CTNNB1", "CTNNB1"), ("CTNNA1", "CTNNA1"),
     ("ITGB1BP1", "ITGB1BP1"), ("HEG1", "HEG1")],
    [("KRIT1", "KRIT1"), ("CCM2", "CCM2"), ("TLNRD1", "MESDC1")],  # TLNRD1 == MESDC1
    [("CDC42", "CDC42"), ("RHOA", "RHOA")],
    [("HMGCR", "HMGCR")],
    [("MAP2K5", "MAP2K5"), ("MAPK7", "MAPK7"), ("KLF4", "KLF4"), ("SP1", "SP1")],
]
GROUP_LABELS = ["Junction/adhesion", "CCM complex", "Actin remodelling", "HMGCR",
                "MEK5-ERK5-KLF4"]
GROUP_COLORS = ["tab:blue", "tab:red", "tab:green", "tab:orange", "tab:purple"]
HIGHLIGHT = {lookup: (disp, gi) for gi, g in enumerate(GROUPS) for disp, lookup in g}

GPU_NAME = r"$\bf{PerturbNMF(GPU)}$"
CPU_NAME = r"$\bf{cNMF\ 3000\ iter\ (CPU)}$"


#%% ---------------------------------------------------------------- load h5mu
def load_h5mu(path):
    with h5py.File(path, "r") as f:
        X = f["mod/cNMF/X"][:]
        progs = f["mod/cNMF/var/_index"].asstr()[:]
        rna = f["mod/rna"]
        ga = rna["obsm/guide_assignment"]
        shape = tuple(int(x) for x in ga.attrs["shape"])
        assign = sparse.csr_matrix((ga["data"][:], ga["indices"][:], ga["indptr"][:]),
                                   shape=shape)
        guide_targets = rna["uns/guide_targets"].asstr()[:]
        barcodes = rna["obs/barcodes"].asstr()[:]
    assert list(progs) == [str(i) for i in range(1, N_PROGRAMS + 1)], progs
    print(f"{path}: loadings {X.shape}, guides {assign.shape}")
    return X, assign, guide_targets, barcodes


Xg, assign, guide_targets, bc_g = load_h5mu(GPU_H5MU)
Xc, assign_c, guide_targets_c, bc_c = load_h5mu(CPU_H5MU)
assert np.array_equal(bc_g, bc_c), "barcodes differ between the two h5mu files"
assert np.array_equal(guide_targets, guide_targets_c), "guide_targets differ"
assert (assign != assign_c).nnz == 0, "guide_assignment differs"
print("barcodes / guides identical across runs")
assign = assign.tocsc()


def row_normalize(X):
    s = X.sum(axis=1, keepdims=True)
    return X / np.where(s == 0, np.nan, s)


Ug, Uc = row_normalize(Xg), row_normalize(Xc)


#%% ---------------------------------------------------------------- log2FC
def cells_for(targets):
    idx = np.where(np.isin(guide_targets, targets))[0]
    return np.asarray(assign[:, idx].sum(axis=1)).ravel() > 0


ref = cells_for(REFERENCE_TARGETS)
print(f"reference cells: {int(ref.sum())}")
ref_g, ref_c = np.nanmean(Ug[ref], 0), np.nanmean(Uc[ref], 0)

rows_g, rows_c, names, ncells = [], [], [], []
for t in pd.unique(guide_targets):
    if t in REFERENCE_TARGETS:
        continue
    m = cells_for([t])
    n = int(m.sum())
    if n < MIN_TEST_CELLS:
        continue
    rows_g.append(np.log2((np.nanmean(Ug[m], 0) + EPS) / (ref_g + EPS)))
    rows_c.append(np.log2((np.nanmean(Uc[m], 0) + EPS) / (ref_c + EPS)))
    names.append(t)
    ncells.append(n)

cols = list(range(1, N_PROGRAMS + 1))
wide_gpu = pd.DataFrame(rows_g, index=names, columns=cols)
wide_cpu = pd.DataFrame(rows_c, index=names, columns=cols)
print(f"{len(names)} regulators x {N_PROGRAMS} programs")
absent = [k for k in HIGHLIGHT if k not in wide_gpu.index]
assert not absent, f"curated regulators missing: {absent}"

long = (wide_cpu.stack().rename("log2fc_cpu").to_frame()
        .join(wide_gpu.stack().rename("log2fc_gpu")))
long.index.names = ["target", "program"]
long = long.reset_index()
long["n_cells"] = long["target"].map(dict(zip(names, ncells)))
long.to_csv(os.path.join(OUTDIR, "log2fc_3000cpu_vs_e8gpu_dt2_0.csv"), index=False)


#%% ---------------------------------------------------------------- program matching
def load_spec(root, dt):
    d = pd.read_csv(os.path.join(root, SPECTRA.format(dt)), sep="\t", index_col=0)
    d.index = d.index.astype(int)
    return d


def cosine(a, b):
    assert list(a.columns) == list(b.columns), "spectra gene columns differ"
    a = a.div(np.linalg.norm(a, axis=1), axis=0)
    b = b.div(np.linalg.norm(b, axis=1), axis=0)
    return a @ b.T


S_gc = cosine(load_spec(RESULT_E8GPU, "2_0"), load_spec(RESULT_SK_CPU_CONVERGE, "2_0"))
match = pd.DataFrame({"gpu_dt2_0": SELECTED_GPU_DT20})
match["cpu3000_dt2_0"] = [int(S_gc.loc[p].idxmax()) for p in match["gpu_dt2_0"]]
match["cos_gpu20_cpu20"] = [S_gc.loc[a, b] for a, b in zip(match["gpu_dt2_0"], match["cpu3000_dt2_0"])]
match["cos_runner_up"] = [S_gc.loc[p].nlargest(2).iloc[1] for p in match["gpu_dt2_0"]]
print(match.round(3).to_string(index=False))
assert match["cpu3000_dt2_0"].is_unique, "two GPU programs share a 3000CPU best match"
match.to_csv(os.path.join(OUTDIR, "program_match_dt2_0.csv"), index=False)

SEL_GPU, SEL_CPU = match["gpu_dt2_0"].tolist(), match["cpu3000_dt2_0"].tolist()
print(f"selected pairs: GPU {SEL_GPU} <-> 3000CPU {SEL_CPU}")


#%% ---------------------------------------------------------------- plotting
def highlight(ax, x, y, names, lim):
    pos = {n: k for k, n in enumerate(names)}
    pad = 0.055 * lim
    texts = []
    for lookup, (disp, gi) in HIGHLIGHT.items():
        k = pos[lookup]
        c = GROUP_COLORS[gi]
        ax.scatter(x[k], y[k], s=14, color=c, edgecolors="white", linewidths=0.4, zorder=4)
        right = x[k] > 0
        texts.append(ax.text(x[k] + (-pad if right else pad), y[k], disp, fontsize=9,
                             color=c, zorder=5, ha="right" if right else "left",
                             va="center",
                             path_effects=[pe.withStroke(linewidth=1.8, foreground="white")]))
    if HAVE_ADJUSTTEXT:
        adjust_text(texts, ax=ax, ensure_inside_axes=True,
                    force_text=(0.5, 0.7), force_static=(0.4, 0.6),
                    expand=(1.35, 1.5), min_arrow_len=2,
                    arrowprops=dict(arrowstyle="-", color="grey", lw=0.6))


def panel(x, y, xlabel, ylabel, stem):
    names = np.asarray(wide_gpu.index)
    m = np.isfinite(x) & np.isfinite(y)
    assert m.all(), f"{(~m).sum()} non-finite means"
    pear, spear = pearsonr(x, y), spearmanr(x, y)
    lim = float(np.max(np.abs(np.concatenate([x, y])))) * 1.12

    fig, ax = plt.subplots(figsize=(6.2, 6.2), constrained_layout=True)
    ax.axhline(0, color="lightgrey", ls="--", lw=0.9, zorder=0)
    ax.axvline(0, color="lightgrey", ls="--", lw=0.9, zorder=0)
    ax.plot([-lim, lim], [-lim, lim], ls="--", color="lightgrey", lw=1, zorder=1)
    ax.scatter(x, y, s=6, alpha=0.35, color="lightgrey", linewidths=0, zorder=2)
    highlight(ax, x, y, names, lim)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel(xlabel, fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.tick_params(labelsize=10)
    ax.text(0.02, 0.98, f"n = {len(x)} regulators\nPearson r = {pear.statistic:.3f}\n"
            f"Spearman rho = {spear.statistic:.3f}",
            transform=ax.transAxes, va="top", ha="left", fontsize=9)
    handles = [Line2D([], [], marker="o", ls="", ms=6, color=c, label=l)
               for c, l in zip(GROUP_COLORS, GROUP_LABELS)]
    handles.append(Line2D([], [], ls="--", color="grey", label="y=x"))
    ax.legend(handles=handles, loc="lower right", fontsize=9, frameon=False)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(os.path.join(OUTDIR, f"{stem}.{ext}"),
                    dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    print(f"{stem}: r={pear.statistic:.3f} rho={spear.statistic:.3f} n={len(x)}")
    return {"panel": stem, "pearson_r": pear.statistic, "pearson_p": pear.pvalue,
            "spearman_rho": spear.statistic, "spearman_p": spear.pvalue, "n_regulators": len(x)}


mean_sel_gpu = wide_gpu[SEL_GPU].mean(axis=1)
mean_sel_cpu = wide_cpu[SEL_CPU].mean(axis=1)
mean_all_gpu = wide_gpu.mean(axis=1)
mean_all_cpu = wide_cpu.mean(axis=1)

nsel = len(SEL_GPU)
stats = [
    panel(mean_sel_cpu.to_numpy(), mean_sel_gpu.to_numpy(),
          f"Mean log2FC over {nsel} selected\n{CPU_NAME} programs (dt 2.0)",
          f"Mean log2FC over {nsel} selected\n{GPU_NAME} programs (dt 2.0)",
          f"scatter_mean_log2fc_selected{nsel}_dt2_0"),
    panel(mean_all_cpu.to_numpy(), mean_all_gpu.to_numpy(),
          f"Mean log2FC over all 60\n{CPU_NAME} programs (dt 2.0)",
          f"Mean log2FC over all 60\n{GPU_NAME} programs (dt 2.0)",
          "scatter_mean_log2fc_all60_dt2_0"),
]
pd.DataFrame(stats).to_csv(os.path.join(OUTDIR, "scatter_stats.csv"), index=False)

per_reg = pd.DataFrame({f"mean_sel{nsel}_cpu": mean_sel_cpu, f"mean_sel{nsel}_gpu": mean_sel_gpu,
                        "mean_all60_cpu": mean_all_cpu, "mean_all60_gpu": mean_all_gpu,
                        "n_cells": ncells}, index=wide_gpu.index)
per_reg.index.name = "target"
per_reg["highlight_group"] = [GROUP_LABELS[HIGHLIGHT[t][1]] if t in HIGHLIGHT else ""
                              for t in per_reg.index]
per_reg.to_csv(os.path.join(OUTDIR, "mean_log2fc_per_regulator.csv"))
print(per_reg.loc[list(HIGHLIGHT)].round(3).to_string())
print(f"outputs -> {OUTDIR}")
