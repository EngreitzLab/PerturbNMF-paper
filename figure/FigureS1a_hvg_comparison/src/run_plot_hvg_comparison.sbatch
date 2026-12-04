#!/bin/bash
#SBATCH -p owners,normal
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH -J hvg_cmp
#SBATCH -o /oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/figure/FigureS1a_hvg_comparison/src/logs/hvg_cmp.%j.out
#SBATCH -e /oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/figure/FigureS1a_hvg_comparison/src/logs/hvg_cmp.%j.err

# GPU torch-cNMF K=40 on 5,000 / 8,000 / all genes: one figure per metric with the three gene sets
# overlaid. Step 1 refreshes the resource tables (sacct + nvidia-smi logs) with the Benchmarking
# collector; step 2 reads 9 runs x (5 eval tables + motif table + k-selection npz) and plots.
#   sbatch run_plot_hvg_comparison.sbatch
# Needs the 5,000-gene EV rerun (Benchmarking/Script/102226_submit_ev_C_hvg5000.sh) to have finished.

set -euo pipefail
cd /oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/figure/FigureS1a_hvg_comparison/src

# ~/.bashrc only runs `conda init` for interactive shells, so source the hook directly
source /oak/stanford/groups/engreitz/Users/ymo/miniforge3/etc/profile.d/conda.sh
conda activate NMF_Benchmarking

BENCH=$(python -c "import sys; sys.path.insert(0, '../../../code'); from paths import BENCHMARKING; print(BENCHMARKING)")
for d in 091126_cnmf_resource 101226_cnmf_hvg_sweep; do
    python "$BENCH/Script/collect_resources.py" --result_dir "$BENCH/Result/$d" --out "../figures/resources_${d%%_*}.csv" > /dev/null
done

python plot_hvg_comparison.py
