#!/bin/bash
#SBATCH -p owners,normal
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH -J eval_3way_plot
#SBATCH -o logs/eval_3way_plot.%j.out
#SBATCH -e logs/eval_3way_plot.%j.err

# Reads the GO / gene set / perturbation / explained-variance tables of the three runs plus
# reconstruction_error.csv, and draws the 5-panel bar figure.

set -euo pipefail
cd /oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/analysis/Figure2b_metric_comparison/src
source /oak/stanford/groups/engreitz/Users/ymo/miniforge3/etc/profile.d/conda.sh
conda activate NMF_Benchmarking
python 02_plot_metrics_3way.py
