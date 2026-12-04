#!/usr/bin/env python
"""
Build the speed-run input: Weissman K562 gwps raw counts x Helen's 2000 overdispersed genes.

sk-cNMF hardcodes genes_file=None and exposes no flag for it, so pre-subsetting the h5ad is the
only way to make it factorize exactly Helen's 2000 genes (her 2023 run's
WeissmanK562gwps.overdispersed_genes.txt, copied into Data/).

Input is Helen's raw file (symlinked as Data/WeissmanK562gwps.raw.h5ad): DENSE float32,
1,989,578 x 8,248, written by anndata 0.6-era code (encoding 0.1.0, categoricals stored as
integer codes + obs/__categories). Modern anndata can't be trusted to read that encoding and a
full dense load would need 65 GB, so this reads X with h5py in row blocks, keeps the 2000
columns, and builds a fresh CSR AnnData.

Caveat for the methods: prepare() recomputes TPM over only the 2000 kept genes, whereas
Helen's TPM was over all genes. Same genes and solver, so timing is comparable.

Outputs (never overwritten):
    Data/WeissmanK562gwps.hvg2000.h5ad            all cells
    Data/WeissmanK562gwps.hvg2000.10kcells.h5ad   nested 10k-cell subset for the smoke run

Run via 00_prep_data.sh -- streams a 65 GB file, not a login-node script.
"""
# %%
import os
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

# Project root holding Data/ and Result/; set by config.sh (export PROJECT=...).
PROJECT = os.environ.get('PROJECT', '/path/to/WeissmanK562_speed_project')
RAW = f'{PROJECT}/Data/WeissmanK562gwps.raw.h5ad'
GENES = f'{PROJECT}/Data/WeissmanK562gwps.overdispersed_genes.txt'
OUT = f'{PROJECT}/Data/WeissmanK562gwps.hvg2000.h5ad'
SMOKE_N = 10_000
SEED = 0
BLOCK = 100_000   # rows per read: 100k x 8248 float32 = 3.3 GB
OBS_KEEP = ['gem_group', 'gene', 'gene_id', 'sgID_AB', 'UMI_count', 'mitopercent']
VAR_KEEP = ['gene_name', 'chr']


def _str(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a], dtype=object)


def read_frame(grp, keep):
    """Old anndata dataframe: index in attrs['_index'], categoricals as codes + __categories."""
    idx = _str(grp[grp.attrs['_index']][:])
    cats = grp['__categories'] if '__categories' in grp else {}
    cols = {}
    for k in keep:
        v = grp[k][:]
        if k in cats:
            v = pd.Categorical.from_codes(v, categories=_str(cats[k][:]))
        cols[k] = v
    return pd.DataFrame(cols, index=pd.Index(idx))


# %%
if os.path.exists(OUT):
    raise SystemExit(f'exists, not overwriting: {OUT}')

with open(GENES) as fh:
    genes = [g.strip() for g in fh if g.strip()]
assert len(genes) == 2000 and len(set(genes)) == 2000, f'{len(genes)} genes in {GENES}'

t0 = time.time()
with h5py.File(RAW, 'r') as h:
    var = read_frame(h['var'], VAR_KEEP)
    obs = read_frame(h['obs'], OBS_KEEP)
    var.index.name = 'gene_id'
    obs.index.name = 'cell_barcode'
    missing = sorted(set(genes) - set(var.index))
    assert not missing, f'{len(missing)} of Helen\'s genes not in raw var: {missing[:5]}'
    # Boolean mask, not a reordered index: keeps the original var order.
    mask = var.index.isin(genes)
    cols = np.flatnonzero(mask)

    X = h['X']
    n_obs, n_vars = X.shape
    assert (n_obs, n_vars) == (len(obs), len(var))
    print(f'raw: {n_obs:,} x {n_vars:,} {X.dtype}, keeping {len(cols)} genes', flush=True)

    blocks = []
    for start in range(0, n_obs, BLOCK):
        dense = X[start:start + BLOCK][:, cols]
        assert dense.min() >= 0, f'negative values in rows {start}+'
        assert np.all(dense == np.floor(dense)), f'non-integer values in rows {start}+'
        blocks.append(sp.csr_matrix(dense))
        print(f'  rows {start:,}-{start + len(dense):,}  {time.time() - t0:.0f}s', flush=True)
    del dense

Xs = sp.vstack(blocks, format='csr')
del blocks

# gem_group as a string category: the pipeline's categorical_key expects labels, not ints.
obs['gem_group'] = obs['gem_group'].astype(str).astype('category')
var = var.loc[mask].copy()
var['gene_id'] = var.index.values

adata = ad.AnnData(X=Xs, obs=obs, var=var)
lib = np.asarray(adata.X.sum(axis=1)).ravel()
print(f'subset: {adata.n_obs:,} x {adata.n_vars:,}, nnz={adata.X.nnz:,}, '
      f'all_integer=True, zero-lib cells={(lib <= 0).sum()}', flush=True)
assert (lib > 0).all(), f'{(lib <= 0).sum()} cells have 0 counts across the 2000 genes'

adata.write(OUT, compression=None)
print(f'wrote {OUT}  ({time.time() - t0:.0f}s)', flush=True)

# %%
# Nested-subset convention of Benchmarking/Script/00_prep_hvg5000.py: one seed-0 permutation,
# first n cells, sorted so cells keep their original order.
order = np.random.default_rng(SEED).permutation(adata.n_obs)
sub = adata[np.sort(order[:SMOKE_N])].copy()
n_zero = int((np.asarray(sub.X.sum(axis=0)).ravel() == 0).sum())
smoke_out = OUT.replace('.h5ad', f'.{SMOKE_N // 1000}kcells.h5ad')
if os.path.exists(smoke_out):
    print(f'exists, not overwriting: {smoke_out}')
else:
    sub.write(smoke_out, compression=None)
    print(f'wrote {smoke_out}: {sub.n_obs:,} x {sub.n_vars:,}, nnz={sub.X.nnz:,}, '
          f'zero-count genes={n_zero}')
