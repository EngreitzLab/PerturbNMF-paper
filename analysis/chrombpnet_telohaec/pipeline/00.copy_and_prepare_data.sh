#!/bin/bash
#SBATCH --job-name=stage_inputs
#SBATCH --mem=4G
#SBATCH --time=1:00:00
#SBATCH --output=%x_%j.log
#SBATCH --error=%x_%j.log

# 00.copy_and_prepare_data.sh
# Purpose: Stage the scE2G inputs for igvf10 telohaec_crispri (sce2g_* paths
#   in dataset_config.sh):
#     - fragments: symlinked, read-only. scE2G's fragments_filtered.tsv.gz is
#       already restricted to chr1-22, X, Y, M, so no main-chromosome filter
#       is needed here (checked: tabix -l lists only these 25 contigs)
#     - ABC candidate-region peaks: copied to data/peaks/<dataset>_<peak_type>_peaks.bed
#   Then run 01 (blacklist filter + narrowPeak) and 02 (GC-matched non-peaks).
#
# Usage:
#   export DATASET_DIR=${CHROMBPNET_ROOT}/telohaec
#   bash 00.copy_and_prepare_data.sh

SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${SCRIPT_DIR}/config.sh"
set -euo pipefail

dataset="${datasets[0]}"
main_chroms="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY chrM"

for f in "${sce2g_fragments}" "${sce2g_fragments}.tbi" "${sce2g_peaks}"; do
    [[ -f "${f}" ]] || { echo "Missing source file: ${f}" >&2; exit 1; }
done

# Refuse to stage over inputs or results from an earlier run (02 would
# silently reuse old non-peaks); archive them first.
for d in "${DATASET_DIR}/data" "${data_path}" "${results_path}/bias_models"; do
    if [[ -e "${d}" ]]; then
        echo "ERROR: ${d} already exists; move it to ${DATASET_DIR}/archive/ first." >&2
        exit 1
    fi
done

# Fragments must only contain contigs that are in chrom_sizes
source "${CONDA_INIT}"
conda activate "${CONDA_ENV}"
extra=$(tabix -l "${sce2g_fragments}" 2>/dev/null | grep -vxF -f <(tr ' ' '\n' <<< "${main_chroms}") || true)
[[ -z "${extra}" ]] || { echo "ERROR: fragments contain non-main contigs: ${extra}" >&2; exit 1; }
extra=$(cut -f1 "${sce2g_peaks}" | sort -u | grep -vxF -f <(tr ' ' '\n' <<< "${main_chroms}") || true)
[[ -z "${extra}" ]] || { echo "ERROR: peaks contain non-main contigs: ${extra}" >&2; exit 1; }

mkdir -p "${fragments_path}" "${DATASET_DIR}/data/peaks"
ln -sfn "${sce2g_fragments}" "${fragments_path}/${dataset}_atac_fragments_main_chrs.tsv.gz"
ln -sfn "${sce2g_fragments}.tbi" "${fragments_path}/${dataset}_atac_fragments_main_chrs.tsv.gz.tbi"
cut -f1-3 "${sce2g_peaks}" > "${DATASET_DIR}/data/peaks/${dataset}_${peak_type}_peaks.bed"

echo "Staged inputs for ${dataset}:"
echo "  fragments : ${fragments_path}/${dataset}_atac_fragments_main_chrs.tsv.gz -> ${sce2g_fragments}"
echo "  peaks     : $(wc -l < "${DATASET_DIR}/data/peaks/${dataset}_${peak_type}_peaks.bed") regions"
echo "Done: 00.copy_and_prepare_data.sh (next: 01.preprocess_peaks.sh, 02.preprocess_nonpeaks.sh)"
