#!/bin/bash
#SBATCH -p owners,normal
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96GB
#SBATCH -J recon_err_3way
#SBATCH -o logs/recon_err_3way.%j.out
#SBATCH -e logs/recon_err_3way.%j.err

# ||X - W_nnls Hn^T||_F for 2021 CPU (dt 0.2), 2026 CPU (dt 2.0), 2026 GPU (dt 2.0).
# Needs each run's Evaluation/60_<dt>/60_consensus_usages_nnls.txt (written by the
# explained-variance step). One streaming pass over X (214,449 x 17,472) per run in
# 20k-cell float64 blocks (~2.8 GB each, a few alive at once) plus W tables.

set -euo pipefail
cd /oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/analysis/Figure2b_metric_comparison/src
source /oak/stanford/groups/engreitz/Users/ymo/miniforge3/etc/profile.d/conda.sh
conda activate NMF_Benchmarking
python 01_compute_reconstruction_error.py
