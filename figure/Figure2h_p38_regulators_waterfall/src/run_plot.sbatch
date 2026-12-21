#!/bin/bash
#SBATCH --job-name=Figure2h_p38_regulators_waterfall
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=%x_%j.out
# Run from this folder: sbatch run_plot.sbatch (no partition set; export SBATCH_PARTITION=<partition>).
# Environment: pixi env "chrombpnet" of this repo (pixi.toml).
set -euo pipefail
# the script folder when run with bash; under sbatch $0 is a spool copy, so use the submission folder
here="$(dirname "$(readlink -f "$0")")"
compgen -G "${here}/plot_*.py" > /dev/null || here="${SLURM_SUBMIT_DIR:?run from the script folder}"
cd "${here}"
pixi run -e chrombpnet python plot_p38_regulators_waterfall.py
