#!/bin/bash
#SBATCH --job-name=wgwps_evalA
#SBATCH --array=0-6
#SBATCH --output=logs/evalA_%A_%a.out
#SBATCH --error=logs/evalA_%A_%a.err
#SBATCH --time=2-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=256G
#SBATCH --mail-type=BEGIN,END,FAIL

# Stage 2 evaluation for the finished CPU mode-A runs (seed 14). One array task per K,
# indexed into KS from config.sh: 0-6 = K10..K100 (finished). K150/K200 = 7,8, submit later:
#   sbatch submit_eval_A.sh                 (K10..K100)
#   sbatch --array=7,8 submit_eval_A.sh     (K150, K200 once inference is done)
#
# Step 1 adds the guide matrix (from obs sgID_AB / gene) and a constant obs['type'] to each
# h5mu -- inference never wrote them, and the perturbation test needs both. Idempotent.
# No categorical test: one condition (K562). Motif skipped.
# 256G: rna X ~13 GB + dense bool guide matrix ~22 GB + EV on 1.99M x 2000 norm_counts.

set -euo pipefail

# Submit from this folder (mkdir -p logs first); SLURM_SUBMIT_DIR locates config.sh.
SCRIPT_DIR=${SCRIPT_DIR:-$SLURM_SUBMIT_DIR}
source "$SCRIPT_DIR/config.sh"

SEED=14
K=${KS[$SLURM_ARRAY_TASK_ID]}
RUN_NAME=A_s${SEED}_K${K}
OUT_DIR="$RESULT/runs/A"
INF="$OUT_DIR/$RUN_NAME/Inference"
EVAL_PIPELINE="$PERTURBNMF/src/Stage2_Evaluation/A_Metrics/Slurm_Version/cNMF_evaluation_pipeline.py"

# From here on, logs go to <run>/Evaluation/logs/; the SBATCH fallback files are removed if empty.
EVAL_LOG_DIR="$OUT_DIR/$RUN_NAME/Evaluation/logs"
mkdir -p "$EVAL_LOG_DIR"
LOG_BASE="$EVAL_LOG_DIR/evalA_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
exec >"$LOG_BASE.out" 2>"$LOG_BASE.err"
for f in "$SCRIPT_DIR/logs/evalA_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}".{out,err}; do
    [ -s "$f" ] || rm -f "$f"
done

for t in $SEL_THRESHS; do
    H5MU="$INF/adata/cNMF_${K}_${t/./_}.h5mu"
    [ -f "$H5MU" ] || { echo "missing $H5MU -- inference not finished?"; exit 1; }
done

set +u   # conda's activate scripts reference unset vars
source "$CONDA_SH"
conda activate NMF_Benchmarking
set -u

echo "=== eval $RUN_NAME | K=$K node=$SLURMD_NODENAME cpus=$SLURM_CPUS_PER_TASK ==="
START=$(date +%s)

python3 "$SCRIPT_DIR/03_add_guide_assignment.py" "$INF"/adata/cNMF_${K}_*.h5mu

python3 "$EVAL_PIPELINE" \
    --out_dir "$OUT_DIR" \
    --run_name "$RUN_NAME" \
    --K "$K" \
    --sel_threshs $SEL_THRESHS \
    --Perform_perturbation \
    --Perform_geneset \
    --Perform_trait \
    --Perform_explained_variance \
    --gwas_data_path "$PERTURBNMF/src/Stage2_Evaluation/Resources/OpenTargets_L2G_Filtered.csv.gz" \
    --X_normalized_path "$INF/cnmf_tmp/Inference.norm_counts.h5ad" \
    --categorical_key type \
    --gene_names_key gene_name \
    --data_key rna \
    --prog_key cNMF \
    --species human \
    --guide_annotation_key non-targeting \
    --reference_mode ntc_only \
    --use_cache \
    --skip_existing

END=$(date +%s)
echo "ELAPSED_SECONDS=$((END - START))"
