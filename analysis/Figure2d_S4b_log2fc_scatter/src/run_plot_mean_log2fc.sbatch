#!/bin/bash
#SBATCH --job-name=mean_log2fc_3000cpu
#SBATCH --partition=engreitz,owners,normal
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --output=/oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/analysis/Figure2d_S4b_log2fc_scatter/src/logs/%x_%j.out

source /oak/stanford/groups/engreitz/Users/ymo/miniforge3/etc/profile.d/conda.sh
conda activate NMF_Benchmarking
cd /oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/analysis/Figure2d_S4b_log2fc_scatter/src
python plot_mean_log2fc_3000cpu_vs_e8gpu.py
