#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=240G
#SBATCH --mail-type=BEGIN,END,FAIL

# ONE K per job: sk-cNMF, 1 CPU core, mode-A solver, Weissman K562 gwps x Helen's 2000 genes.
# Do not sbatch this directly -- submit_all.sh sets the job name, per-K --time and log paths:
#   bash submit_all.sh 14            # all Ks in config.sh, one job each
#   bash submit_all.sh 14 10 20      # just K=10 and K=20
#   bash submit_all.sh 14 --smoke    # 10k cells, K=10, 4 replicates
#
# --mem=240G is driven by run_refit, not factorize: k_selection_plot() densifies
# norm_counts.X - usages.dot(spectra) at 1,989,578 x 2000 float64 = 32 GB per copy, ~3-4 live.
# 240G still fits a 256 GB node. With MaxMemPerCPU=64000 (as on the partition used) this allocates
# 4 CPUs; OMP_NUM_THREADS=1 keeps the 1-core baseline, so cpu_efficiency reads ~1/4 of wall.
#
# --skip_existing: if a K times out at 7 days, resubmitting the same K (deliberately, after
# looking at the log) continues from the replicates already on disk.

set -euo pipefail

K=${1:?usage: submit_cpu.sh <K> <seed>}
SEED=${2:?usage: submit_cpu.sh <K> <seed>}
source "${SCRIPT_DIR:?submit through submit_all.sh, which exports SCRIPT_DIR}/config.sh"

SEEDS_ARG="--nmf_seeds_path $SEED_DIR/seeds_${SEED}_K${K}.npy"
if [[ "${SMOKE:-0}" == 1 ]]; then
    RESULT="$PROJECT/Result/smoke"
    DATA="$SMOKE_DATA"
    # >=4: consensus uses n_neighbors = int(0.3 * n_iter); n_iter=2 gives 0 -> 0/0 NaN density
    # -> "Zero components remain after density filtering" (smoke job 47708108).
    NUMITER=4
    SEEDS_ARG=""   # seed files hold 10 seeds; cnmf warns/misaligns when n_iter != len(seeds)
fi

RUN_NAME=A_s${SEED}_K${K}
OUT_DIR="$RESULT/runs/A"
mkdir -p "$RESULT/logs" "$RESULT/provenance" "$OUT_DIR"

set_host_threads "$HOST_THREADS"
record_provenance "$RESULT/provenance/${RUN_NAME}_${SLURM_JOB_ID:-nojob}.txt"
echo "data=$DATA" >> "$RESULT/provenance/${RUN_NAME}_${SLURM_JOB_ID:-nojob}.txt"

eval "$(conda shell.bash hook)"
conda activate sk-cNMF
export PYTHONPATH="$PERTURBNMF/src:${PYTHONPATH:-}"

echo "=== $RUN_NAME | seed=$SEED K=$K numiter=$NUMITER cpus=${SLURM_CPUS_PER_TASK:-?} limit=${SLURM_JOB_TIMELIMIT:-?} ==="
echo "data=$DATA"
START=$(date +%s)

python "$SK_PIPELINE" \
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
    $SK_SOLVER \
    $DATA_KEYS \
    $STEPS_SK \
    --skip_existing

END=$(date +%s)
echo "ELAPSED_SECONDS=$((END - START))"
report_resources
