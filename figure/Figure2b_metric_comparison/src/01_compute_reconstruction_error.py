#%%
"""
Reconstruction error ||X - W Hn^T||_F of the K=60 consensus factorization, for three runs.

    CPU2021  Helen's 2021 sk-cNMF        Result/2021_CPU                            dt 0.2
    CPU2026  sk-cNMF, converged          Result/080726_2kG_sk_60_coverge_recompiled dt 2.0
    GPU2026  torch-cNMF, e8              Result/073126_2kG_torch_e8_64              dt 2.0

W and H are exactly the ones Stage-2 explained_variance.py uses (explained_variance.py:139-196),
so this error and the explained-variance panel describe the same fit:

    H   Inference/Inference.spectra.k_60.dt_<dt>.consensus.txt, each program normalized to sum 1
    W   Evaluation/60_<dt>/60_consensus_usages_nnls.txt -- the NNLS refit of the usages against
        norm_counts with H fixed, written by explained_variance.py (usage_source='nnls')

Because W is refit against X, the three runs are on the same scale and no per-cell scale fit
is needed (unlike eval_metrics_comparison/src/compute_reconstruction_error.py, which used the
saved consensus usages).  Each run is scored against its own cnmf_tmp norm_counts (see NORM_COUNTS_OVERRIDE); the script
checks that the three X's have the same cells, genes and sum of squares.

One streaming pass over X per run, 20k cells per block.

Input : per run, H / W above + <run>/Inference/cnmf_tmp/Inference.norm_counts.h5ad
Output: figures/reconstruction_error.csv   (one row per run)
"""

import os
import sys
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
from paths import RESULT_E8GPU, RESULT_2021CPU, RESULT_SK_CPU_CONVERGE, figures_dir

OUT_DIR = figures_dir("Figure2b_metric_comparison")

#%% ---- config ----
K = 60
RUNS = {                                   # run -> (result root, density threshold)
    "CPU2021": (RESULT_2021CPU, 0.2),
    "CPU2026": (RESULT_SK_CPU_CONVERGE, 2.0),
    "GPU2026": (RESULT_E8GPU, 2.0),
}
ORDER = ["CPU2021", "CPU2026", "GPU2026"]

SPECTRA_FILE = "Inference/Inference.spectra.k_{k}.dt_{t}.consensus.txt"
USAGES_FILE = "Evaluation/{k}_{t}/{k}_consensus_usages_nnls.txt"
NORM_COUNTS = "Inference/cnmf_tmp/Inference.norm_counts.h5ad"
# 073126_2kG_torch_e8_64's norm_counts (and 2021_CPU's, a symlink to it) is corrupted (bad HDF5
# object header, last written by the cancelled refit job 40521616). 080326_2kG_torch_e8_64 holds
# a copy with the same cells, genes and values; the main() checks confirm it matches CPU2026's.
NORM_COUNTS_OVERRIDE = {
    run: os.path.join(os.path.dirname(RESULT_E8GPU), "080326_2kG_torch_e8_64", NORM_COUNTS)
    for run in ("CPU2021", "GPU2026")
}

BLOCK = 20_000


#%% ---- io ----
def _paths(run):
    root, thresh = RUNS[run]
    t = str(thresh).replace(".", "_")
    return (os.path.join(root, SPECTRA_FILE.format(k=K, t=t)),
            os.path.join(root, USAGES_FILE.format(k=K, t=t)),
            NORM_COUNTS_OVERRIDE.get(run, os.path.join(root, NORM_COUNTS)))


def preflight():
    missing = [p for run in ORDER for p in _paths(run) if not os.path.exists(p)]
    if missing:
        print(f"ERROR: {len(missing)} required input file(s) not found:")
        for m in missing:
            print(f"  {m}")
        raise FileNotFoundError(f"{len(missing)} required input file(s) missing.")


def _read_index(group):
    """obs/var index, following _index (h5ad >= 0.7) or the legacy 'index' dataset."""
    key = group.attrs.get("_index", "index")
    vals = group[key][:]
    return np.array([v.decode() if isinstance(v, bytes) else v for v in vals])


def read_X_meta(path):
    """Cell names, gene names and X layout without loading X (dense dataset or CSR group)."""
    with h5py.File(path, "r") as f:
        obs_names = _read_index(f["obs"])
        var_names = _read_index(f["var"])
        x = f["X"]
        is_sparse = isinstance(x, h5py.Group)
        shape = tuple(x.attrs["shape"]) if is_sparse else x.shape
        if is_sparse and x.attrs.get("encoding-type", "csr_matrix") != "csr_matrix":
            raise ValueError(f"X is {x.attrs['encoding-type']}; only dense or CSR handled.")
    return obs_names, var_names, shape, is_sparse


def iter_X_blocks(path, n_cells, n_genes, is_sparse):
    """Yield (start, dense float64 block) over row blocks of X."""
    with h5py.File(path, "r") as f:
        x = f["X"]
        for start in range(0, n_cells, BLOCK):
            stop = min(start + BLOCK, n_cells)
            if is_sparse:
                indptr = x["indptr"][start:stop + 1]
                lo, hi = int(indptr[0]), int(indptr[-1])
                block = sp.csr_matrix(
                    (x["data"][lo:hi].astype(np.float64), x["indices"][lo:hi],
                     indptr - indptr[0]),
                    shape=(stop - start, n_genes)).toarray()
            else:
                block = np.asarray(x[start:stop], dtype=np.float64)
            yield start, block


def load_factors(run, obs_names, var_names):
    """W (cells x K) and column-normalized H (K x genes), reindexed onto X's cells and genes."""
    spectra_path, usages_path, _ = _paths(run)
    H = pd.read_csv(spectra_path, sep="\t", index_col=0)          # programs x genes
    W = pd.read_csv(usages_path, sep="\t", index_col=0)           # cells x programs
    W.index = W.index.astype(str)

    missing_genes = set(var_names) - set(H.columns)
    missing_cells = set(obs_names) - set(W.index)
    if missing_genes or missing_cells:
        raise ValueError(f"{run}: {len(missing_cells)} cells and {len(missing_genes)} genes "
                         f"of X are absent from the factors.")

    H = H.loc[:, var_names].to_numpy(dtype=np.float64)
    H = H / H.sum(1, keepdims=True)          # same as explained_variance.py: H / H.sum(0) on genes x K
    W = W.loc[obs_names].to_numpy(dtype=np.float64)
    if W.shape[1] != K or H.shape[0] != K:
        raise ValueError(f"{run}: expected rank {K}, got W {W.shape}, H {H.shape}.")
    return W, H


#%% ---- streaming pass ----
def reconstruction_error(run):
    _, _, x_path = _paths(run)
    obs_names, var_names, shape, is_sparse = read_X_meta(x_path)
    n_cells, n_genes = shape
    print(f"[{run}] X {n_cells:,} x {n_genes:,} ({'CSR' if is_sparse else 'dense'})\n  {x_path}",
          flush=True)
    W, H = load_factors(run, obs_names, var_names)

    xx = sse = 0.0
    col_sum = np.zeros(n_genes)              # for the centered total sum of squares
    for start, xb in iter_X_blocks(x_path, n_cells, n_genes, is_sparse):
        rb = W[start:start + xb.shape[0]] @ H
        xx += float(np.einsum("ij,ij->", xb, xb))
        sse += float(np.einsum("ij,ij->", xb - rb, xb - rb))
        col_sum += xb.sum(0)
        print(f"[{run}] cells {start:,}-{start + xb.shape[0]:,}", flush=True)

    tss_centered = xx - float((col_sum ** 2).sum()) / n_cells
    return {
        "run": run,
        "sel_thresh": RUNS[run][1],
        "n_cells": n_cells,
        "n_genes": n_genes,
        "K": K,
        "sum_squares_X": xx,
        "sse": sse,
        "frobenius": np.sqrt(sse),
        "rmse": np.sqrt(sse / (float(n_cells) * n_genes)),
        "frac_sum_squares_explained": 1.0 - sse / xx,
        "frac_centered_ss_explained": 1.0 - sse / tss_centered,
        "obs_hash": hash(tuple(obs_names)),
        "var_hash": hash(tuple(var_names)),
    }


#%% ---- main ----
def main():
    preflight()
    df = pd.DataFrame([reconstruction_error(run) for run in ORDER])

    # The three X's must be the same matrix, or the errors are not comparable.
    for col in ("n_cells", "n_genes", "obs_hash", "var_hash"):
        if df[col].nunique() != 1:
            raise ValueError(f"norm_counts differ across runs in {col}:\n{df[['run', col]]}")
    ss = df["sum_squares_X"].to_numpy()
    if np.max(np.abs(ss - ss[0])) / ss[0] > 1e-6:
        raise ValueError(f"norm_counts sum of squares differ across runs: {ss}")
    df = df.drop(columns=["obs_hash", "var_hash"])

    csv_path = os.path.join(OUT_DIR, "reconstruction_error.csv")
    df.to_csv(csv_path, index=False)
    print("\n" + df.to_string(index=False, float_format=lambda v: f"{v:,.6g}"))
    print(f"\nSaved:\n  {csv_path}")


if __name__ == "__main__":
    main()

# %%
