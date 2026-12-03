#%% imports & config
# Program-by-program comparison of CPU sk-cNMF (run to convergence, 3000 iter) vs
# GPU torch-cNMF (tol 1e-8), K=60, both at density threshold 2.0.
#
# Rows = GPU programs (fixed order p1..p60), columns = CPU programs. Two metrics, each
# Hungarian-matched (CPU columns reordered) so the 1:1 best pairing sits on the diagonal:
#   1. top-300 gene overlap: cell (i, j) = genes shared by the top 300 of GPU program i and CPU program j
#   2. Pearson r:            cell (i, j) = correlation of the full spectra (17,472 genes)
# Then a zoom onto selected GPU programs, each paired with its best-matching CPU program.
#
# Outputs (figures/):
#   pearson_matrix.csv, overlap_matrix_top300.csv              full 60 x 60, original order
#   *_matched.csv, clustermap_*_matched.{png,pdf,svg}          CPU columns reordered by Hungarian matching
#   matched_partners.csv                                       per GPU program: overlap and Pearson CPU partners
#   selected/heatmap_*_selected.{png,pdf,svg}, *.csv           zoom onto SELECTED_GPU_PROGRAMS

import os
import sys

import matplotlib
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
from paths import RESULT_E8GPU, RESULT_SK_CPU_CONVERGE, figures_dir

# Keep text editable in Illustrator.
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"

ANALYSIS = "program_comparison"
K = 60
DT = "2_0"
TOP_N = 300
CPU_LABEL = "CPU sk-cNMF (3000 iter)"
GPU_LABEL = "GPU torch-cNMF (tol 1e-8)"
# GPU programs (dt 2.0 IDs) shown in the zoom. Each is paired with the CPU program of highest
# Pearson r. This equals the Hungarian partner for all but GPU p30: Hungarian -> CPU p56
# (2 shared top genes), best match -> CPU p17 (r = 0.70; p17 is Hungarian-matched to GPU p29).
SELECTED_GPU_PROGRAMS = [17, 39, 30, 27, 23, 22]

out_dir = figures_dir(ANALYSIS)
sel_dir = figures_dir(ANALYSIS, "selected")


#%% helpers
def load_spectra(run_root):
    path = os.path.join(run_root, f"Inference/Inference.spectra.k_{K}.dt_{DT}.consensus.txt")
    df = pd.read_csv(path, sep="\t", index_col=0)
    df.index = [f"p{i}" for i in df.index]
    return df


def align_to(df, reference):
    """Align df's genes POSITIONALLY to reference (both runs share the gene universe and order)."""
    if df.shape != reference.shape:
        raise ValueError(f"shape mismatch: {reference.shape} vs {df.shape}")
    n_agree = sum(a.split(":")[0] == b.split(":")[0] for a, b in zip(reference.columns, df.columns))
    print(f"positional header agreement: {n_agree}/{reference.shape[1]} gene symbols identical")
    if n_agree < 17400:
        raise ValueError("headers disagree position-for-position; positional alignment is unsafe")
    df = df.copy()
    df.columns = reference.columns
    return df


def top_overlap_matrix(rows, cols, n):
    """cell (i, j) = number of genes shared by the top n of rows program i and cols program j."""
    row_top = {p: set(r.nlargest(n).index) for p, r in rows.iterrows()}
    col_top = {p: set(r.nlargest(n).index) for p, r in cols.iterrows()}
    return pd.DataFrame([[len(row_top[i] & col_top[j]) for j in cols.index] for i in rows.index],
                        index=rows.index, columns=cols.index)


def pearson_matrix(rows, cols):
    """Row-wise mean-center + L2-normalize, then dot -> Pearson r over all genes."""
    def unit(M):
        M = M - M.mean(axis=1, keepdims=True)
        return M / np.linalg.norm(M, axis=1, keepdims=True)
    return pd.DataFrame(unit(rows.values.astype(float)) @ unit(cols.values.astype(float)).T,
                        index=rows.index, columns=cols.index)


def hungarian_match(M):
    """Reorder M's columns so each row's matched partner sits on the diagonal."""
    _, col_ind = linear_sum_assignment(-M.values.astype(float))   # negate to maximize
    return M.iloc[:, col_ind]


def save_fig(fig, stem):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{stem}.{ext}", dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    print(f"saved {stem}.png / .pdf / .svg")


def matched_clustermap(M, stem, vmin, vmax, cbar_label, title):
    """Rows/cols are already Hungarian-ordered, so clustering is off and dendrograms hidden."""
    g = sns.clustermap(M, row_cluster=False, col_cluster=False, cmap="RdBu_r", center=0,
                       vmin=vmin, vmax=vmax, figsize=(11, 10), linewidths=0.1, linecolor="0.9",
                       cbar_kws={"label": cbar_label}, xticklabels=True, yticklabels=True)
    g.ax_row_dendrogram.set_visible(False)
    g.ax_col_dendrogram.set_visible(False)
    g.ax_heatmap.set_xlabel(f"{CPU_LABEL}, reordered to best match")
    g.ax_heatmap.set_ylabel(GPU_LABEL)
    g.ax_heatmap.tick_params(labelsize=6)
    g.figure.suptitle(title, y=1.03, fontsize=12)
    save_fig(g.figure, stem)


def selected_heatmap(M, stem, fmt, vmin, vmax, cbar_label, title):
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    sns.heatmap(M, ax=ax, cmap="RdBu_r", center=0, vmin=vmin, vmax=vmax,
                annot=True, fmt=fmt, annot_kws={"size": 9}, linewidths=0.5, linecolor="0.9",
                square=True, cbar_kws={"label": cbar_label})
    ax.set_xlabel(f"{CPU_LABEL}, matched partner")
    ax.set_ylabel(GPU_LABEL)
    ax.set_title(title, fontsize=11)
    plt.setp(ax.get_yticklabels(), rotation=0)
    fig.tight_layout()
    save_fig(fig, stem)


#%% load spectra (CPU is the gene-order reference)
cpu = load_spectra(RESULT_SK_CPU_CONVERGE)
gpu = align_to(load_spectra(RESULT_E8GPU), cpu)
print(f"CPU: {cpu.shape[0]} programs x {cpu.shape[1]} genes; GPU: {gpu.shape[0]} x {gpu.shape[1]}")


#%% full 60 x 60 comparison, Hungarian-matched
overlap = top_overlap_matrix(gpu, cpu, TOP_N)
pearson = pearson_matrix(gpu, cpu)
overlap.to_csv(os.path.join(out_dir, f"overlap_matrix_top{TOP_N}.csv"))
pearson.to_csv(os.path.join(out_dir, "pearson_matrix.csv"))

overlap_matched = hungarian_match(overlap)
pearson_matched = hungarian_match(pearson)
overlap_matched.to_csv(os.path.join(out_dir, f"overlap_matrix_top{TOP_N}_matched.csv"))
pearson_matched.to_csv(os.path.join(out_dir, "pearson_matrix_matched.csv"))
diag_ov = np.diag(overlap_matched.values)
diag_pr = np.diag(pearson_matched.values)
print(f"top-{TOP_N} overlap diagonal: min {diag_ov.min()}, median {np.median(diag_ov):.0f}, max {diag_ov.max()}")
print(f"Pearson r diagonal: min {diag_pr.min():.4f}, median {np.median(diag_pr):.4f}, max {diag_pr.max():.4f}")

note = f"(K={K}, dt 2.0)\nCPU columns reordered (Hungarian) so best match is on the diagonal"
matched_clustermap(overlap_matched, os.path.join(out_dir, f"clustermap_top{TOP_N}_overlap_matched"),
                   0, TOP_N, f"shared genes (top {TOP_N})",
                   f"Shared top-{TOP_N} genes: {GPU_LABEL} vs {CPU_LABEL} {note}")
matched_clustermap(pearson_matched, os.path.join(out_dir, "clustermap_pearson_matched"),
                   -1, 1, "Pearson r", f"Spectra Pearson r: {GPU_LABEL} vs {CPU_LABEL} {note}")

partners = pd.DataFrame({
    "overlap_partner": overlap_matched.columns,
    f"top{TOP_N}_overlap": diag_ov,
    "pearson_partner": pearson_matched.columns,
    "pearson_r": diag_pr,
}, index=pd.Index(gpu.index, name="gpu_program"))
partners["same_partner"] = partners["overlap_partner"] == partners["pearson_partner"]
partners.to_csv(os.path.join(out_dir, "matched_partners.csv"))


#%% zoom onto selected GPU programs (GPU rows, best-match CPU partner columns)
gpu_rows = [f"p{p}" for p in SELECTED_GPU_PROGRAMS]
cpu_cols = [pearson.loc[g].idxmax() for g in gpu_rows]

ov_sel = overlap.loc[gpu_rows, cpu_cols].copy()
pr_sel = pearson.loc[gpu_rows, cpu_cols].copy()
for M in (ov_sel, pr_sel):
    M.index = [f"GPU {g}" for g in gpu_rows]
    M.columns = [f"CPU {c}" for c in cpu_cols]
ov_sel.to_csv(os.path.join(sel_dir, f"overlap_matrix_top{TOP_N}_selected.csv"))
pr_sel.to_csv(os.path.join(sel_dir, "pearson_matrix_selected.csv"))

pairs = pd.DataFrame({
    "gpu_program": gpu_rows,
    "cpu_partner": cpu_cols,
    f"shared_top{TOP_N}": np.diag(ov_sel.values),
    "pearson_r": np.diag(pr_sel.values),
    "hungarian_partner": partners.loc[gpu_rows, "pearson_partner"].values,
})
pairs.to_csv(os.path.join(sel_dir, "selected_pair_summary.csv"), index=False)
print(pairs.round(4).to_string(index=False))

note = f"{GPU_LABEL} vs\n{CPU_LABEL} (K={K}, dt 2.0)"
selected_heatmap(ov_sel, os.path.join(sel_dir, f"heatmap_top{TOP_N}_overlap_selected"), "d", 0, TOP_N,
                 f"shared genes (top {TOP_N})", f"Shared top-{TOP_N} genes, selected programs\n{note}")
selected_heatmap(pr_sel, os.path.join(sel_dir, "heatmap_pearson_selected"), ".2f", -1, 1,
                 "Pearson r", f"Spectra Pearson r, selected programs\n{note}")

# %%
