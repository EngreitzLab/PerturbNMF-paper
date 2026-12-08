#!/bin/bash
#SBATCH --job-name=avg_contribs
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=2:00:00
#SBATCH --array=0
#SBATCH --output=%x_%j.log
#SBATCH --error=%x_%j.log

# =============================================================================
# 06.average_contrib_scores.sh
# Purpose: Average DeepLIFT contribution scores across all 5 folds for
#          each dataset. One SLURM array job per dataset.
#
# Why: Each fold's model was trained on a different 80/20 data split, so
#      its contribution scores carry fold-specific noise. Averaging reduces
#      this noise and gives a more robust signal for motif discovery.
#      This follows the Greenleaf lab approach (their step 05-average_deepshaps).
#
# score_types: read from dataset_config.sh (counts by default; SCORE_TYPES overrides).
#   average_contrib_scores.py skips a score type whose output already exists.
#
# Input:  ${full_model_dir}/{dataset}_{peak_type}_fold_{0..4}/interpretation/
#             interpretation.{score_type}_scores.h5  (step 05 output)
# Output: ${averaged_dir}/{dataset}/{dataset}_average_shaps.{score_type}.h5
#
# Usage:
#   export DATASET_DIR=${CHROMBPNET_ROOT}/telohaec
#   sbatch 06.average_contrib_scores.sh            # all datasets (array 0-4)
#   sbatch --array=0 06.average_contrib_scores.sh  # dataset 0 only
#
# Prerequisites: 05.get_contrib_scores.sh must have completed for all folds.
# =============================================================================

SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${SCRIPT_DIR}/config.sh"

dataset="${datasets[${SLURM_ARRAY_TASK_ID}]}"
[[ -z "${dataset}" ]] && { echo "No dataset at array index ${SLURM_ARRAY_TASK_ID}, exiting."; exit 0; }

# score types come from dataset_config.sh (score_types=( ... )); default: profile
[[ -n "${score_types+x}" ]] || score_types=("profile")

out_dir="${averaged_dir}/${dataset}"
mkdir -p "${out_dir}" "${log_dir}"

source "${CONDA_INIT}"
conda activate "${CONDA_ENV}"

for score_type in "${score_types[@]}"; do
    echo "[$(date)] [${dataset} ${score_type}] Averaging contribution scores..."
    python "${SCRIPT_DIR}/average_contrib_scores.py" \
        --dataset "${dataset}" \
        --folds "${folds[@]}" \
        --full-model-dir "${full_model_dir_selected}" \
        --peak-type "${peak_type}" \
        --score-type "${score_type}" \
        --out-dir "${out_dir}"
done

echo "Done"
