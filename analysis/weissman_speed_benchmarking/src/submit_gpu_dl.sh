#!/bin/bash
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=256G
#SBATCH --gpus=1
#SBATCH --constraint=GPU_MEM:80GB
#SBATCH --mail-type=BEGIN,END,FAIL

# ONE K per job: torch-cNMF dataloader (100,000 cells/batch, X on host), one 80 GB GPU.
# Same data, K and NMF seeds as submit_cpu.sh. Do not sbatch directly -- use
#   bash submit_all.sh 14 --gpu [K ...]       or     bash submit_all.sh 14 --gpu --smoke
#
# --mem=256G: the host holds X (1,989,578 x 2000) and run_refit densifies the residual at
# float64 = 32 GB per copy, ~3-4 live (same as the CPU runs). gpu partition MaxMemPerCPU is
# 32 GB, hence 8 CPUs; the BLAS budget stays at HOST_THREADS_GPU=4 like Benchmarking F.
# Run name F_s{seed}_K{K} so Benchmarking/Script/collect_resources.py parses it as mode F
# (its DEVICE label says 50k batches; this run is 100k -- see config.sh).

set -euo pipefail

K=${1:?usage: submit_gpu_dl.sh <K> <seed>}
SEED=${2:?usage: submit_gpu_dl.sh <K> <seed>}
source "${SCRIPT_DIR:?submit through submit_all.sh, which exports SCRIPT_DIR}/config.sh"

SEEDS_ARG="--nmf_seeds_path $SEED_DIR/seeds_${SEED}_K${K}.npy"
SOLVER="$TORCH_SOLVER_DL"
if [[ "${SMOKE:-0}" == 1 ]]; then
    RESULT="$PROJECT/Result/smoke"
    DATA="$SMOKE_DATA"
    NUMITER=4        # >=4, see submit_cpu.sh
    SEEDS_ARG=""
    SOLVER="${SOLVER/--minibatch_size 100000/--minibatch_size 5000}"   # 10k cells -> 2 batches
fi

RUN_NAME=F_s${SEED}_K${K}
OUT_DIR="$RESULT/runs/F"
mkdir -p "$RESULT/logs" "$RESULT/provenance" "$RESULT/gpulog" "$OUT_DIR"

set_host_threads "$HOST_THREADS_GPU"
PROV="$RESULT/provenance/${RUN_NAME}_${SLURM_JOB_ID:-nojob}.txt"
record_provenance "$PROV"
echo "data=$DATA" >> "$PROV"
echo "solver=$SOLVER" >> "$PROV"

eval "$(conda shell.bash hook)"
conda activate torch-nmf-dl
export PYTHONPATH="$PERTURBNMF/src:${PYTHONPATH:-}"

GPULOG="$RESULT/gpulog/${RUN_NAME}_${SLURM_JOB_ID:-nojob}.csv"
MONITOR_PID=$(start_gpu_monitor "$GPULOG")
trap 'kill $MONITOR_PID 2>/dev/null || true' EXIT

echo "=== $RUN_NAME | seed=$SEED K=$K numiter=$NUMITER gpu=$(nvidia-smi --query-gpu=name --format=csv,noheader) limit=${SLURM_JOB_TIMELIMIT:-?} ==="
echo "data=$DATA"
START=$(date +%s)

python "$TORCH_PIPELINE" \
    --counts_fn "$DATA" \
    --output_directory "$OUT_DIR" \
    --run_name "$RUN_NAME" \
    --species human \
    --K "$K" \
    --numiter "$NUMITER" \
    --numhvgenes "$NUMHVGENES" \
    --sel_threshs $SEL_THRESHS \
    --seed "$SEED" \
    $SEEDS_ARG \
    --use_gpu \
    --n_jobs "$HOST_THREADS_GPU" \
    $SOLVER \
    $DATA_KEYS \
    $STEPS_TORCH \
    --skip_existing

END=$(date +%s)
kill $MONITOR_PID 2>/dev/null || true

echo "ELAPSED_SECONDS=$((END - START))"
echo "PEAK_VRAM_MIB=$(awk -F', ' '{gsub(/ MiB/,"",$5); if($5+0>m) m=$5+0} END{print m+0}' "$GPULOG")"
report_resources
