#!/usr/bin/env python
"""
Per-replicate NMF wall times (CPU mode A and GPU mode F) from file mtimes -- works for jobs that timed out, too.

factorize() runs the replicates of one K serially and writes
cnmf_tmp/Inference.spectra.k_{K}.iter_{i}.df.npz as each one finishes, so
    replicate i time = mtime(iter_i) - mtime(previous finish)
with the first replicate measured from Inference.nmf_params.df.npz, the last file prepare()
writes. Replicates that ran in a later resubmitted job (--skip_existing) are flagged by a gap
that spans job boundaries; read those against the provenance/ files.

Whole-job wall/CPU/RSS: Benchmarking/Script/collect_resources.py --result_dir <Result/BENCH_ID>.

Usage:
    python 02_replicate_times.py                      # Result/101326_cpu_hvg2000
    python 02_replicate_times.py --result_dir .../Result/smoke
"""
# %%
import argparse
import glob
import os
import re

import pandas as pd

# Project root holding Data/ and Result/; set by config.sh (export PROJECT=...).
PROJECT = os.environ.get('PROJECT', '/path/to/WeissmanK562_speed_project')


def replicate_times(run_dir):
    tmp = f'{run_dir}/Inference/cnmf_tmp'
    start_fn = f'{tmp}/Inference.nmf_params.df.npz'
    if not os.path.exists(start_fn):
        return []
    rows = []
    for fn in glob.glob(f'{tmp}/Inference.spectra.k_*.iter_*.df.npz'):
        k, i = map(int, re.search(r'k_(\d+)\.iter_(\d+)', fn).groups())
        rows.append({'K': k, 'iter': i, 'finished': os.path.getmtime(fn)})
    rows.sort(key=lambda r: r['finished'])
    prev = os.path.getmtime(start_fn)
    for r in rows:
        r['replicate_s'] = r['finished'] - prev
        prev = r['finished']
        r['finished'] = pd.Timestamp(r['finished'], unit='s', tz='UTC').tz_convert('US/Pacific')
    return rows


# %%
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--result_dir', default=f'{PROJECT}/Result/101326_cpu_hvg2000')
    args = ap.parse_args()

    rows = []
    for run_dir in sorted(glob.glob(f'{args.result_dir}/runs/*/*_s*_K*')):
        run = os.path.basename(run_dir)
        for r in replicate_times(run_dir):
            rows.append({'run_name': run, 'mode': run.split('_')[0], **r})
    if not rows:
        raise SystemExit(f'no replicate files under {args.result_dir}/runs')

    df = pd.DataFrame(rows)
    df['replicate_h'] = df['replicate_s'] / 3600
    out = f'{args.result_dir}/replicate_times.csv'
    df.to_csv(out, index=False)

    summ = (df.groupby('run_name')
              .agg(mode=('mode', 'first'), K=('K', 'first'), n_done=('iter', 'size'),
                   median_h=('replicate_h', 'median'), total_h=('replicate_h', 'sum'))
              .sort_values(['mode', 'K']))
    # Extrapolations: 10 replicates (mode A), 100 replicates (Helen's numiter).
    summ['proj_10rep_h'] = summ['median_h'] * 10
    summ['proj_100rep_d'] = summ['median_h'] * 100 / 24
    print(summ.round(2).to_string())
    print(f'wrote {out}')


if __name__ == '__main__':
    main()
