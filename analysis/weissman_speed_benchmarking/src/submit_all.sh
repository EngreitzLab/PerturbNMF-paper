#!/bin/bash
# Submit one independent sbatch job per K (no array), each with its own --time from config.sh.
#   bash submit_all.sh <seed> [K ...]               # CPU sk-cNMF, default: every K in config.sh
#   bash submit_all.sh <seed> --gpu [K ...]         # GPU torch-cNMF dataloader, 100k cells/batch
#   bash submit_all.sh <seed> [--gpu] --smoke       # 10k cells, K=10, 4 replicates
set -euo pipefail

SEED=${1:?usage: submit_all.sh <seed> [--gpu] [--smoke | K ...]}
shift
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/config.sh"

BACKEND=cpu
if [[ "${1:-}" == "--gpu" ]]; then BACKEND=gpu; shift; fi
if [[ $BACKEND == gpu ]]; then
    JOB_SCRIPT="$SCRIPT_DIR/submit_gpu_dl.sh"; TAG=F
else
    JOB_SCRIPT="$SCRIPT_DIR/submit_cpu.sh";    TAG=A
fi

if [[ "${1:-}" == "--smoke" ]]; then
    LOGS="$PROJECT/Result/smoke/logs"
    mkdir -p "$LOGS"
    [[ $BACKEND == gpu ]] && MEM=64G || MEM=16G
    sbatch -J "wgwps_smoke_${TAG}_K10_s${SEED}" -t 02:00:00 --mem=$MEM --mail-type=END,FAIL \
        -o "$LOGS/%x_%j.out" -e "$LOGS/%x_%j.err" \
        --export=ALL,SMOKE=1 "$JOB_SCRIPT" 10 "$SEED"
    exit 0
fi

[[ -f "$DATA" ]] || { echo "missing $DATA -- run 00_prep_data.sh first" >&2; exit 1; }
LOGS="$RESULT/logs"
mkdir -p "$LOGS"

[[ $# -gt 0 ]] || set -- "${KS[@]}"
for K in "$@"; do
    # bash 4.2 here: no `declare -n`, so pick the per-backend map explicitly.
    if [[ $BACKEND == gpu ]]; then T=${GPU_TIME_LIMIT[$K]:-}; else T=${TIME_LIMIT[$K]:-}; fi
    [[ -n "$T" ]] || { echo "no time limit for K=$K in config.sh" >&2; exit 1; }
    SEEDS="$SEED_DIR/seeds_${SEED}_K${K}.npy"
    [[ -f "$SEEDS" ]] || { echo "missing $SEEDS -- run 01_make_seeds.sh $SEED" >&2; exit 1; }
    JID=$(sbatch --parsable -J "wgwps_${TAG}_K${K}_s${SEED}" -t "$T" \
        -o "$LOGS/%x_%j.out" -e "$LOGS/%x_%j.err" \
        "$JOB_SCRIPT" "$K" "$SEED")
    echo "$BACKEND K=$K  time=$T  job=$JID"
done
