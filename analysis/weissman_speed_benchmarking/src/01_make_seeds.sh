#!/bin/bash
# Per-K NMF seed files for master seed 14. Reuses Benchmarking's bench_seeds.py (its default
# K list is the same sorted 9-K list as config.sh), so seeds_14_K{K}.npy here are byte-identical
# to Benchmarking/Data/seeds/seeds_14_K{K}.npy and the mode A rows. Light; fine on any node.
set -euo pipefail

source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"

eval "$(conda shell.bash hook)"
conda activate sk-cNMF

python "$BENCH/Script/bench_seeds.py" --out_dir "$SEED_DIR" --K "${KS[@]}" --seeds "${@:-14}" \
    --numiter "$NUMITER"
