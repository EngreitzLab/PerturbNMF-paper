#!/bin/bash
#SBATCH --job-name=bias_train
#SBATCH --mem=128G
#SBATCH --cpus-per-task=4
#SBATCH -G 1
# Pin to GPUs the loaded cuda/11.5 supports (compute capability <= 8.6:
# Volta/Turing/Ampere). Excludes Ada (GPU_CC 8.9) and Hopper H100/H200 (9.0),
# which cuda 11.5 cannot drive efficiently.
#SBATCH --constraint="GPU_CC:7.0|GPU_CC:7.5|GPU_CC:8.0|GPU_CC:8.6"
#SBATCH --time=2-0
#SBATCH --array=0-4
#SBATCH --output=%x_%A_%a.log
#SBATCH --error=%x_%A_%a.log

# 03.0.train_bias_model.sh
# Purpose: Train Tn5 bias models on bias_dataset (defined in dataset_config.sh),
#   then compute fast QC metrics (counts/profile Pearson r, JSD) - the metrics
#   select_bias_model.py (03.1) reads. The expensive interpretation +
#   TF-MoDISco QC only runs on the selected bias model, in 03.2.
#
# Two modes, chosen by bias_fallback in dataset_config.sh:
#
#   bias_fallback=true: array index = fold index (0-4).
#     Try bias_factors in order (0.5, then 0.6, then 0.7) and stop at the first
#     factor whose training succeeds. A failed attempt's output directory is
#     kept as <dir>_failed for inspection. The factor used is written to
#     ${results_path}/bias_models/selection/fallback_fold_<fold>.txt; copy it
#     into fold_bias_suffix in dataset_config.sh.
#
#   bias_fallback unset/false (sweep mode): array index maps to
#     fold x bias_factor: task_id = fold_idx * n_factors + factor_idx;
#     submit with --array=0-$(( n_folds * n_factors - 1 )).
#
# Usage:
#   export DATASET_DIR=${CHROMBPNET_ROOT}/telohaec
#   sbatch --array=0 03.0.train_bias_model.sh    # fold 0 only (test)
#   sbatch 03.0.train_bias_model.sh              # all folds
#
# Then 03.1.select_bias.sh (QC tables/plots), 03.2.qc_selected_bias.sh,
# 04.0.train_full_model.sh.

SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${SCRIPT_DIR}/config.sh"

n_factors=${#bias_factors[@]}
if [[ "${bias_fallback:-false}" == "true" ]]; then
    fold="${folds[$SLURM_ARRAY_TASK_ID]}"
    factor_indices=( $(seq 0 $(( n_factors - 1 ))) )
else
    fold="${folds[$(( SLURM_ARRAY_TASK_ID / n_factors ))]}"
    factor_indices=( $(( SLURM_ARRAY_TASK_ID % n_factors )) )
fi
[[ -z "${fold}" ]] && { echo "Invalid array index ${SLURM_ARRAY_TASK_ID}, exiting."; exit 0; }

ml devel
ml system
ml cairo
ml pango/1.40.10
ml cuda/11.5.0
ml cudnn/8.6.0.163

source "${CONDA_INIT}"
conda activate "${CONDA_ENV}"

export CUDA_VISIBLE_DEVICES=0
export TF_FORCE_GPU_ALLOW_GROWTH=true

fragments_file="${fragments_path}/${bias_dataset}_atac_fragments_main_chrs.tsv.gz"
peaks_file="${data_path}/${bias_dataset}_${peak_type}_peaks_no_blacklist.narrowPeak"
negatives_file="${data_path}/${bias_dataset}/output_${peak_type}_fold_${fold}_negatives.bed"
fold_json="${folds_dir}/fold_${fold}.json"
file_prefix="${bias_dataset}_${peak_type}_fold_${fold}"

for f in "${fragments_file}" "${peaks_file}" "${negatives_file}" "${fold_json}"; do
    [[ -f "${f}" ]] || { echo "  Missing input: ${f}" >&2; exit 1; }
done

trained_suffix=""
for factor_idx in "${factor_indices[@]}"; do
    bf="${bias_factors[$factor_idx]}"
    suffix="${bias_suffixes_sweep[$factor_idx]}"
    out_dir="${results_path}/bias_models/bias_model${suffix}/${file_prefix}"
    model_file="${out_dir}/models/${file_prefix}_bias.h5"

    echo "[$(date)] [fold ${fold} bias=${bf}] Training bias model"
    echo "  output dir : ${out_dir}"

    if [[ -f "${model_file}" ]]; then
        echo "  Model already trained, skipping training."
        trained_suffix="${suffix}"
        break
    fi

    rm -rf "${out_dir}"
    mkdir -p "${out_dir}"

    chrombpnet bias train \
        -ifrag "${fragments_file}" \
        -d "ATAC" \
        -g "${genome_fa}" \
        -c "${chrom_sizes}" \
        -p "${peaks_file}" \
        -n "${negatives_file}" \
        -fl "${fold_json}" \
        -b "${bf}" \
        -o "${out_dir}" \
        -fp "${file_prefix}"
    status=$?

    if [[ ${status} -eq 0 && -f "${model_file}" ]]; then
        trained_suffix="${suffix}"
        break
    fi

    echo "WARNING: chrombpnet bias train failed for fold ${fold} bias=${bf} (exit ${status})." >&2
    rm -rf "${out_dir}_failed"
    mv "${out_dir}" "${out_dir}_failed"
    echo "  Failed attempt kept in ${out_dir}_failed" >&2
done

if [[ -z "${trained_suffix}" ]]; then
    echo "ERROR: no bias model trained for fold ${fold} (tried factors: $(for i in "${factor_indices[@]}"; do printf '%s ' "${bias_factors[$i]}"; done))." >&2
    exit 1
fi

if [[ "${bias_fallback:-false}" == "true" ]]; then
    selection_dir="${results_path}/bias_models/selection"
    mkdir -p "${selection_dir}"
    echo "${trained_suffix}" > "${selection_dir}/fallback_fold_${fold}.txt"
    echo "  Fold ${fold}: bias model ${trained_suffix} recorded in ${selection_dir}/fallback_fold_${fold}.txt"
fi

echo "[$(date)] [fold ${fold} bias suffix ${trained_suffix}] Computing fast QC metrics."

python "${SCRIPT_DIR}/predict_bias_metrics.py" \
    --bias-model "${model_file}" \
    --output-dir "${out_dir}" \
    --file-prefix "${file_prefix}" \
    --genome "${genome_fa}" \
    --fold-json "${fold_json}"

echo "[$(date)] [fold ${fold} bias suffix ${trained_suffix}] Done."
