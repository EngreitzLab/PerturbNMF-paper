#!/usr/bin/env python
"""
Per-iteration NMF cost vs number of genes, to extrapolate the 2k-gene speed runs to ~20k genes.

Same 200k cells (4 x 50k row blocks of the raw K562 gwps file), three gene sets:
    hvg2000  Helen's 2000 overdispersed genes (what the speed runs used)
    all8248  every gene in the raw file (Weissman already dropped low-expression genes)
    g20000   all8248 + 11,752 synthetic Poisson genes whose means are drawn from the lowest
             10% of real gene means -- the real extra genes sit below Weissman's filter, so
             this over- rather than under-states their nonzeros.
X is built like sk-cNMF prepare(): counts on the kept genes, float64, scaled to unit variance
without centering (sc.pp.scale zero_center=False).

--backend cpu : sklearn non_negative_factorization, cd / frobenius / random init, 1 thread
                (mode A), tol=0 so exactly --n_iter iterations run.
--backend gpu : nmf_torch halsvar dataloader, float32, minibatch 100k (mode F), dense X,
                tol=0 / patience off so exactly --n_iter epochs run.
Writes one CSV row per (gene set, K): seconds per iteration, nnz/cell, X bytes.

Usage:
    python 04_gene_scaling_bench.py --backend cpu --out <csv>
    python 04_gene_scaling_bench.py --backend gpu --out <csv>
"""
# %%
import argparse
import os
import time

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

# Project root holding Data/ and Result/; set by config.sh (export PROJECT=...).
PROJECT = os.environ.get('PROJECT', '/path/to/WeissmanK562_speed_project')
RAW = f'{PROJECT}/Data/WeissmanK562gwps.raw.h5ad'
GENES = f'{PROJECT}/Data/WeissmanK562gwps.overdispersed_genes.txt'
BLOCK_STARTS = [0, 500_000, 1_000_000, 1_500_000]
BLOCK_N = 50_000
N_TARGET = 20_000
SEED = 0


def load_counts():
    """200k x 8248 raw counts (CSR float64) and gene ids, read with h5py like 00_prep_data.py."""
    with h5py.File(RAW, 'r') as h:
        var_grp = h['var']
        var_idx = var_grp[var_grp.attrs['_index']][:]
        var_idx = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in var_idx])
        blocks = [sp.csr_matrix(h['X'][s:s + BLOCK_N].astype(np.float64)) for s in BLOCK_STARTS]
    return sp.vstack(blocks, format='csr'), var_idx


def add_synthetic(X, n_total, rng):
    """Append Poisson genes with means drawn from the lowest 10% of real gene means."""
    means = np.asarray(X.mean(axis=0)).ravel()
    low = means[means <= np.quantile(means, 0.1)]
    n_add = n_total - X.shape[1]
    lam = rng.choice(low, size=n_add, replace=True)
    cols = []
    for start in range(0, n_add, 1000):
        lam_b = lam[start:start + 1000]
        cols.append(sp.csr_matrix(rng.poisson(lam_b, size=(X.shape[0], len(lam_b))).astype(np.float64)))
    return sp.hstack([X] + cols, format='csr')


def unit_var(X):
    """sc.pp.scale(zero_center=False) on CSR: divide each gene by its std."""
    mean = np.asarray(X.mean(axis=0)).ravel()
    sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
    std = np.sqrt(np.maximum(sq - mean ** 2, 0))
    std[std == 0] = 1
    return (X @ sp.diags(1 / std)).tocsr()


def time_cpu(X, K, n_iter):
    from sklearn.decomposition import non_negative_factorization
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        t0 = time.perf_counter()
        _, _, n = non_negative_factorization(X, n_components=K, init='random', solver='cd',
                                             beta_loss='frobenius', tol=0, max_iter=n_iter,
                                             random_state=SEED)
        dt = time.perf_counter() - t0
    return dt / n, n


def time_gpu(X, K, n_iter):
    import torch
    from nmf_torch import run_nmf
    Xd = X.toarray().astype(np.float32)
    torch.cuda.synchronize()
    t0 = time.perf_counter()
    run_nmf(Xd, n_components=K, init='random', beta_loss='frobenius', algo='halsvar',
            mode='dataloader', tol=0, random_state=SEED, use_gpu=True, fp_precision='float',
            minibatch_size=100_000, minibatch_max_epoch=n_iter, minibatch_patience=None)
    torch.cuda.synchronize()
    return (time.perf_counter() - t0) / n_iter, n_iter


# %%
if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--backend', choices=['cpu', 'gpu'], required=True)
    ap.add_argument('--Ks', type=int, nargs='+', default=[10, 50, 150])
    ap.add_argument('--n_iter', type=int, default=10)
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    t0 = time.time()
    counts, gene_ids = load_counts()
    print(f'loaded {counts.shape} nnz/cell={counts.nnz / counts.shape[0]:.0f} ({time.time() - t0:.0f}s)', flush=True)
    with open(GENES) as fh:
        hvg = {g.strip() for g in fh if g.strip()}
    rng = np.random.default_rng(SEED)
    sets = {
        'hvg2000': counts[:, np.flatnonzero(np.isin(gene_ids, list(hvg)))],
        'all8248': counts,
        'g20000': add_synthetic(counts, N_TARGET, rng),
    }

    timer = time_cpu if args.backend == 'cpu' else time_gpu
    rows = []
    for name, C in sets.items():
        X = unit_var(C)
        for K in args.Ks:
            sec, n = timer(X, K, args.n_iter)
            row = dict(backend=args.backend, gene_set=name, n_genes=X.shape[1], n_cells=X.shape[0],
                       nnz_per_cell=X.nnz / X.shape[0], K=K, n_iter=n, sec_per_iter=sec)
            rows.append(row)
            print(row, flush=True)
            pd.DataFrame(rows).to_csv(args.out, index=False)
    print(f'done ({time.time() - t0:.0f}s) -> {args.out}')
