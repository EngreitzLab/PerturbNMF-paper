#!/bin/bash
#SBATCH --job-name=modisco_avg
#SBATCH --mem=128G
#SBATCH --cpus-per-task=4
#SBATCH --time=4-0
#SBATCH --array=0
#SBATCH --output=%x_%j.log
#SBATCH --error=%x_%j.log

# 08.run_modisco.sh
# Purpose: Run TF-MoDISco on fold-averaged contribution scores (step 06/07).
#          One SLURM array job per dataset; produces ONE modisco result per
#          dataset per score type (rather than one per fold), which is then
#          used for the unified motif compendium.
#
# Why run on averaged scores:
#   Averaging contribution scores across folds before MoDISco improves
#   signal-to-noise ratio, so the discovered patterns are more reproducible
#   and biologically meaningful. This is the standard approach in the
#   Greenleaf lab ChromBPNet pipeline.
#
# score_types: read from dataset_config.sh (counts by default; SCORE_TYPES overrides).
#
# Resources: tfmodisco-lite is CPU-only (no GPU request). The 4-day time limit needs
# a partition / QOS that allows more than the usual 2-day walltime; set them at
# submission, e.g. sbatch --partition=<partition> --qos=<long_qos> 08.run_modisco.sh
#
# Input:  results/contrib_scores/{dataset}/{dataset}_average_shaps.{score_type}.h5  (step 06/07)
# Output: ${averaged_dir}/{dataset}/modisco/
#             modisco_{score_type}_results.h5
#             {score_type}_report/
#
# Usage:
#   export DATASET_DIR=${CHROMBPNET_ROOT}/telohaec
#   sbatch 08.run_modisco.sh            # dataset 0
#
# Prerequisites: 06.average_contrib_scores.sh must have completed.

SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${SCRIPT_DIR}/config.sh"

dataset="${datasets[${SLURM_ARRAY_TASK_ID}]}"
[[ -z "${dataset}" ]] && { echo "No dataset at array index ${SLURM_ARRAY_TASK_ID}, exiting."; exit 0; }

# score types come from dataset_config.sh (score_types=( ... )); default: profile
[[ -n "${score_types+x}" ]] || score_types=("profile")

mkdir -p "${log_dir}"
for score_type in "${score_types[@]}"; do
    mkdir -p "${averaged_dir}/${dataset}/modisco/${score_type}_report"
done

ml devel
ml system
ml cairo
ml pango/1.40.10

source "${CONDA_INIT}"
conda activate "${CONDA_ENV}"

for score_type in "${score_types[@]}"; do
    echo "[$(date)] Dataset ${dataset}: running MoDISco on averaged ${score_type} scores..."

    modisco motifs \
        -i "${averaged_dir}/${dataset}/${dataset}_average_shaps.${score_type}.h5" \
        -n 500000 \
        -o "${averaged_dir}/${dataset}/modisco/modisco_${score_type}_results.h5" \
        -w 500 \
        -v

    modisco report \
        -i "${averaged_dir}/${dataset}/modisco/modisco_${score_type}_results.h5" \
        -o "${averaged_dir}/${dataset}/modisco/${score_type}_report" \
        -s "${averaged_dir}/${dataset}/modisco/${score_type}_report" \
        -m "${ref_db_meme}"

    echo "[$(date)] Dataset ${dataset}: ${score_type} MoDISco complete"
done
