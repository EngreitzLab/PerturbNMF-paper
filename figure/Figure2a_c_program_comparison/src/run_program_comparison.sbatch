#!/bin/bash
#SBATCH --job-name=program_comparison
#SBATCH --output=logs/%j.out
#SBATCH --error=logs/%j.err
#SBATCH --partition=engreitz,owners,normal
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Submit from this directory:  mkdir -p logs && sbatch run_program_comparison.sbatch

set -euo pipefail
source /oak/stanford/groups/engreitz/Users/ymo/miniforge3/etc/profile.d/conda.sh
conda activate programDE
python program_comparison.py
