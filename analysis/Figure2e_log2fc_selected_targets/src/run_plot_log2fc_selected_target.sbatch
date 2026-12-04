#!/bin/bash
#SBATCH --job-name=log2fc_sel_dt2_0
#SBATCH --partition=engreitz,owners,normal
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=/oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/analysis/Figure2e_log2fc_selected_targets/src/logs/%x_%j.out

source /oak/stanford/groups/engreitz/Users/ymo/miniforge3/etc/profile.d/conda.sh
conda activate NMF_Benchmarking
cd /oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/analysis/Figure2e_log2fc_selected_targets/src
python plot_log2fc_selected_target_e8gpu_dt2_0.py
