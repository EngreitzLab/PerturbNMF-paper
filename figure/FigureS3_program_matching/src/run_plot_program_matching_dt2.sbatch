#!/bin/bash
# CPU vs GPU (A s14 vs C s14) overlaid on CPU seed 14 vs 0 program matching at dt 2.0,
# cosine + top-300 overlap, square panels, font 14. Recomputes the matched diagonal.
#SBATCH --job-name=prog_match_dt2
#SBATCH -p owners,normal
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8GB
#SBATCH --output=/oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/figure/FigureS3_program_matching/src/logs/prog_match_dt2_%j.out
#SBATCH --error=/oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/figure/FigureS3_program_matching/src/logs/prog_match_dt2_%j.err

set -euo pipefail

source /oak/stanford/groups/engreitz/Users/ymo/miniforge3/etc/profile.d/conda.sh
conda activate programDE
export MPLBACKEND=Agg

python -u /oak/stanford/groups/engreitz/Users/ymo/Project/PerturbNMF-paper/figure/FigureS3_program_matching/src/plot_program_matching_dt2.py "$@"
