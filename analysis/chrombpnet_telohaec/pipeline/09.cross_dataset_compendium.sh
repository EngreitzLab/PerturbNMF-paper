#!/bin/bash
#SBATCH --job-name=cross_dataset_compendium
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16
#SBATCH --time=6:00:00
#SBATCH --output=%x_%j.log
#SBATCH --error=%x_%j.log

# 09.cross_dataset_compendium.sh
# Purpose: Build a non-redundant, annotated motif compendium from the
#          teloHAEC-CRISPRi MoDISco result only (no
#          pooling with the IGVF datasets, whose igvf_endothelial motifs come
#          from d0-bias models). Output format is unchanged, so step 10 and the
#          export (12) work as before.
#
# Input:  ${averaged_dir}/<dataset>/modisco/modisco_counts_results.h5 (step 08)
# Output (inside ${collab_dir}/results/compendium/modisco_compiled/):
#   modisco_compiled.h5         - clustered motifs for Fi-NeMo
#   modisco_compendium.meme     - MEME format
#   modisco_compendium.mc       - pickled MotifCompendium object
#   modisco_compendium_meta.tsv - per-motif annotations + cluster IDs
#   modisco_config.tsv          - dataset -> H5 path mapping used for this run
#
# Usage:
#   export DATASET_DIR=${CHROMBPNET_ROOT}/telohaec
#   sbatch 09.cross_dataset_compendium.sh

SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${SCRIPT_DIR}/config.sh"
collab_dir="${RERUN_ROOT}"  # run root (CHROMBPNET_ROOT, set in config.sh)

out_dir="${collab_dir}/results/compendium/modisco_compiled"
log_dir="${collab_dir}/results/logs"
mkdir -p "${out_dir}" "${log_dir}"

# Dataset label -> MoDISco H5 (label telohaec_crispri, as in the original teloHAEC run)
declare -A h5_map=(
    [${export_dataset_label}]="${averaged_dir}/${datasets[0]}/modisco/modisco_counts_results.h5"
)

# Build config TSV
config_tsv="${out_dir}/modisco_config.tsv"
echo "# dataset    modisco_h5" > "${config_tsv}"

for dataset in "${!h5_map[@]}"; do
    h5="${h5_map[$dataset]}"
    if [[ ! -f "${h5}" ]]; then
        echo "ERROR: ${dataset}: MoDISco H5 not found: ${h5}. Run 08.run_modisco.sh first." >&2
        exit 1
    fi
    echo -e "${dataset}\t${h5}" >> "${config_tsv}"
    echo "  [OK]   ${dataset}: ${h5}"
done

n_found=$(grep -c "^[^#]" "${config_tsv}" || true)
echo "[$(date)] Config TSV: ${config_tsv} (${n_found} dataset(s))"

# Run MotifCompendium clustering + annotation
source "${CONDA_INIT}"
conda activate "${motif_compendium_conda}"

echo "[$(date)] Running MotifCompendium across ${n_found} datasets (threshold=${motif_compendium_threshold})..."

python "${SCRIPT_DIR}/motif_compendium.py" \
    --config    "${config_tsv}" \
    --out-dir   "${out_dir}" \
    --ref-db    "${ref_db_meme}" \
    --threshold "${motif_compendium_threshold}" \
    --cpus      "${SLURM_CPUS_PER_TASK:-16}"

if [[ ! -f "${out_dir}/modisco_compiled.h5" ]]; then
    echo "ERROR: modisco_compiled.h5 not produced. Check the log above." >&2
    exit 1
fi

echo "[$(date)] Cross-dataset compendium complete."
echo "  Compiled H5  : ${out_dir}/modisco_compiled.h5"
echo "  Annotations  : ${out_dir}/modisco_compendium_meta.tsv"
echo "  MEME         : ${out_dir}/modisco_compendium.meme"
