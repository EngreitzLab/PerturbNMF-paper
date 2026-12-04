#!/bin/bash
# Submit both gene-scaling benchmarks (CPU 1 thread, Sherlock GPU) -> Result/111726_gene_scaling_bench/
# Usage: bash 04_gene_scaling_bench.sh
set -euo pipefail

source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh"   # PROJECT, SCRIPT_DIR, CONDA_SH
OUT=$PROJECT/Result/111726_gene_scaling_bench
mkdir -p "$OUT/logs"
PY=$SCRIPT_DIR/04_gene_scaling_bench.py

sbatch --job-name=genescale_cpu --time=24:00:00 --cpus-per-task=2 --mem=128G \
    --output="$OUT/logs/cpu_%j.out" --error="$OUT/logs/cpu_%j.err" \
    --wrap="source $CONDA_SH && export PROJECT=$PROJECT && conda activate sk-cNMF && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 && python $PY --backend cpu --out $OUT/cpu.csv"

sbatch --job-name=genescale_gpu --partition=gpu --gpus=1 --constraint=GPU_SKU:H100_SXM5 --time=12:00:00 --cpus-per-task=8 --mem=192G \
    --output="$OUT/logs/gpu_%j.out" --error="$OUT/logs/gpu_%j.err" \
    --wrap="source $CONDA_SH && export PROJECT=$PROJECT && conda activate torch-nmf-dl && nvidia-smi -L && python $PY --backend gpu --out $OUT/gpu_h100.csv"
