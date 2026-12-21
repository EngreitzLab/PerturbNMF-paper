#!/bin/bash
#SBATCH --job-name=p38_nfi_motif_tests
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%j.out
# P38 / NFI motif tests: steps 01-03 in order; each step's log goes to ../logs/<step>.log.
# The scripts set no partition: export SBATCH_PARTITION=<partition> before sbatch.
# Environment: the pixi env of this repo (pixi run -e chrombpnet bash src/run_all.sh), or PYTHON=/path/to/python.
set -euo pipefail
cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")"
PY="${PYTHON:-python}"
mkdir -p ../logs
for step in 01_motif_loading_correlation 02_motif_enrichment 03_prepare_program_data; do
    echo "== ${step}"
    "$PY" "${step}.py" > "../logs/${step}.log" 2>&1 || { echo "FAILED: see logs/${step}.log"; exit 1; }
done
echo "done"
