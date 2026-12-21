#!/bin/bash
# config.sh - Pipeline configuration for ChromBPNet (teloHAEC-CRISPRi)
# Sourced at the top of every pipeline script.
#
# Outputs never go into this repository. Set CHROMBPNET_ROOT to the run folder
# before submitting any job; it holds telohaec/ (dataset_config.sh, data/,
# results/), results/ (motif compendium) and perturbnmf_motif_hits/ (step 12):
#
#   export CHROMBPNET_ROOT=/path/to/chrombpnet_telohaec
#   mkdir -p ${CHROMBPNET_ROOT}/telohaec
#   cp dataset_config.example.sh ${CHROMBPNET_ROOT}/telohaec/dataset_config.sh   # then edit it
#   cd analysis/chrombpnet_telohaec/pipeline && sbatch 01.preprocess_peaks.sh
#
# CHROMBPNET_ROOT and DATASET_DIR are propagated to SLURM jobs (--export=ALL default).

# Pipeline script directory (auto-detected)
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"

if [[ -z "${CHROMBPNET_ROOT:-}" ]]; then
    echo "ERROR: export CHROMBPNET_ROOT=/path/to/chrombpnet_telohaec first." >&2
    exit 1
fi
RERUN_ROOT="$(cd "${CHROMBPNET_ROOT}" 2>/dev/null && pwd)" || {
    echo "ERROR: CHROMBPNET_ROOT=${CHROMBPNET_ROOT} does not exist." >&2
    exit 1
}
export CHROMBPNET_ROOT="${RERUN_ROOT}"
# DATASET_DIR is always <root>/telohaec; any other exported value is rejected so
# a DATASET_DIR left over from another ChromBPNet project is never written to.
DATASET_DIR="${DATASET_DIR:-${RERUN_ROOT}/telohaec}"
DATASET_DIR="$(cd "${DATASET_DIR}" 2>/dev/null && pwd)" || {
    echo "ERROR: DATASET_DIR does not exist." >&2
    exit 1
}
if [[ "${DATASET_DIR}" != "${RERUN_ROOT}/telohaec" ]]; then
    echo "ERROR: DATASET_DIR=${DATASET_DIR} is not ${RERUN_ROOT}/telohaec." >&2
    echo "  unset DATASET_DIR (or export it to ${RERUN_ROOT}/telohaec)." >&2
    exit 1
fi
if [[ ! -f "${DATASET_DIR}/dataset_config.sh" ]]; then
    echo "ERROR: ${DATASET_DIR}/dataset_config.sh missing; copy dataset_config.example.sh there." >&2
    exit 1
fi
export DATASET_DIR

# Dataset-specific parameters (datasets, genome, fragments path, bias config)
# results_path and data_path are available to dataset_config.sh
source "${DATASET_DIR}/dataset_config.sh"

# Dataset paths (all data and results are rooted at DATASET_DIR)
results_path="${DATASET_DIR}/results"
data_path="${results_path}/preprocessing"

# Output directories
full_model_dir="${results_path}/full_models"
full_model_dir_selected="${full_model_dir}" # alias kept for script compatibility
predictions_dir="${results_path}/predictions"
averaged_dir="${results_path}/contrib_scores"
compendium_dir="${results_path}/compendium"
log_dir="${results_path}/logs"
modisco_compiled_dir="${compendium_dir}/modisco_compiled"
finemo_unified_dir="${results_path}/finemo_unified"

# Algorithm parameters
# (defaults; dataset_config.sh may override them)
finemo_alpha="${finemo_alpha:-0.8}" # Fi-NeMo hit-calling threshold (lower = more hits)
motif_compendium_threshold="${motif_compendium_threshold:-0.95}" # Leiden clustering similarity cutoff (step 09)

# Machine-specific settings (set in dataset_config.sh; defaults below)
# MotifCompendium reference database in MEME format (steps 08, 09, 12), from the
# MotifCompendium release (kundajelab/MotifCompendium)
ref_db_meme="${ref_db_meme:?set ref_db_meme in dataset_config.sh}"
# Conda environments: create them from envs/<name>.yml, then give their names or prefixes
CONDA_INIT="${CONDA_INIT:-$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh}"
CONDA_ENV="${CONDA_ENV:-chrombpnet}"
finemo_conda="${finemo_conda:-finemo}"
motif_compendium_conda="${motif_compendium_conda:-motif_compendium}"
