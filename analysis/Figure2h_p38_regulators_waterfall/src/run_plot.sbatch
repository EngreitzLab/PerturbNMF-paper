#!/bin/bash
#SBATCH --job-name=111126_p38_waterfall
#SBATCH --output=/oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/analysis/Figure2h_p38_regulators_waterfall/src/logs/%j.out
#SBATCH --error=/oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/analysis/Figure2h_p38_regulators_waterfall/src/logs/%j.err
#SBATCH --partition=engreitz,owners,normal
#SBATCH --time=00:15:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

set -euo pipefail
SCRIPT_DIR="/oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/analysis/Figure2h_p38_regulators_waterfall/src"
cd "$SCRIPT_DIR"
source /oak/stanford/groups/engreitz/Users/ymo/miniforge3/etc/profile.d/conda.sh
conda activate NMF_Benchmarking
python "$SCRIPT_DIR/plot_p38_waterfall.py"
