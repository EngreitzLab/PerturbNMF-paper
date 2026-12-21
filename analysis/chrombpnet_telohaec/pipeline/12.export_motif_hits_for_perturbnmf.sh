#!/bin/bash
#SBATCH --job-name=export_motif_hits
#SBATCH --mem=32G
#SBATCH --cpus-per-task=2
#SBATCH --time=4:00:00
#SBATCH --output=%x_%j.log
#SBATCH --error=%x_%j.log

# 12.export_motif_hits_for_perturbnmf.sh
# Purpose: Export the Fi-NeMo hits + compendium annotation as the motif-hit
#   table used by PerturbNMF (motif_hits_telohaec_crispri.tsv.gz). Wrapper
#   around export_motif_hits_for_perturbnmf.py, with the
#   same filters: CWM similarity >= 0.8, annotation score >= 0.8, overlaps
#   > 3 bp collapsed, score = hit_coefficient.
#
# Input:  ${collab_dir}/results/compendium/modisco_compiled/   (step 09)
#         ${finemo_unified_dir}/<dataset>_<peak_type>/          (steps 10-11)
# Output: ${collab_dir}/perturbnmf_motif_hits/
#
# Usage:
#   export DATASET_DIR=${CHROMBPNET_ROOT}/telohaec
#   sbatch 12.export_motif_hits_for_perturbnmf.sh

SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${SCRIPT_DIR}/config.sh"
set -euo pipefail

collab_dir="${RERUN_ROOT}"  # run root (CHROMBPNET_ROOT, set in config.sh)
compendium_dir="${collab_dir}/results/compendium/modisco_compiled"
out_dir="${collab_dir}/perturbnmf_motif_hits"
finemo_dir="${finemo_unified_dir}/${datasets[0]}_${peak_type}"

for f in "${compendium_dir}/modisco_compendium.mc" "${finemo_dir}/hits.tsv" \
    "${finemo_dir}/finemo_report/motif_report.tsv" "${ref_db_meme}" "${motif_db_metadata}"; do
    [[ -f "${f}" ]] || { echo "Missing input: ${f}" >&2; exit 1; }
done

source "${CONDA_INIT}"
conda activate "${motif_compendium_conda}"
export PATH="${PATH}:${CONDA_ENV}/bin" # bgzip, tabix

python "${SCRIPT_DIR}/export_motif_hits_for_perturbnmf.py" \
    --compendium-dir "${compendium_dir}" \
    --finemo-dirs "${export_dataset_label}=${finemo_dir}" \
    --db-meme "${ref_db_meme}" \
    --db-metadata "${motif_db_metadata}" \
    --min-annotation-score "${export_min_annotation_score}" \
    --min-cwm-similarity "${export_min_cwm_similarity}" \
    --overlap-bp "${export_overlap_bp}" \
    --out-dir "${out_dir}"

ls -la "${out_dir}"
echo "Done: 12.export_motif_hits_for_perturbnmf.sh"
