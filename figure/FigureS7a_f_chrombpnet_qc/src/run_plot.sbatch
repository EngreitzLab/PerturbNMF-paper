#!/bin/bash
#SBATCH --job-name=FigureS7a_f_chrombpnet_qc
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --output=%x_%j.out
# Run from this folder: sbatch run_plot.sbatch (no partition set; export SBATCH_PARTITION=<partition>).
# Environment: pixi env "chrombpnet" of this repo (pixi.toml). S7a counts 395M fragments on its first run (~8 min).
set -euo pipefail
# the script folder when run with bash; under sbatch $0 is a spool copy, so use the submission folder
here="$(dirname "$(readlink -f "$0")")"
compgen -G "${here}/plot_*.py" > /dev/null || here="${SLURM_SUBMIT_DIR:?run from the script folder}"
cd "${here}"
for panel in a_atac_fragments b_peaks_sce2g c_scatter_pred_obs d_model_performance e_modisco_seqlets f_finemo_cwm_similarity; do
    echo "== S7${panel}"
    pixi run -e chrombpnet python "plot_S7${panel}.py"
done
