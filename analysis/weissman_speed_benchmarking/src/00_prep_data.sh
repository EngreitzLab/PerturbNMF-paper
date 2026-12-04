#!/bin/bash
#SBATCH --job-name=prep_wgwps_hvg2000
#SBATCH --output=logs/prep_%j.out
#SBATCH --error=logs/prep_%j.err
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --mail-type=END,FAIL

# Builds Data/WeissmanK562gwps.hvg2000.h5ad (raw counts x Helen's 2000 genes, CSR) and the
# 10k-cell smoke subset. 96G: one 3.3 GB dense row block at a time plus the growing CSR
# (2M x 2000 at <=100% density is <=24 GB with indices) and one copy at vstack/write.
# `seff <jobid>` after it ends gives the real requirement.

set -euo pipefail

# Submit from this folder (mkdir -p logs first); SLURM_SUBMIT_DIR locates config.sh.
SCRIPT_DIR=${SCRIPT_DIR:-$SLURM_SUBMIT_DIR}
source "$SCRIPT_DIR/config.sh"

eval "$(conda shell.bash hook)"
conda activate sk-cNMF

START=$(date +%s)
python "$SCRIPT_DIR/00_prep_data.py"
END=$(date +%s)

echo "Elapsed: $((END - START)) s"
echo "--- sstat: live peak RSS (final: seff $SLURM_JOB_ID after it ends) ---"
sstat -j "${SLURM_JOB_ID}.batch" --format=JobID%20,MaxRSS,AveRSS,MaxVMSize,AveCPU \
    2>/dev/null || echo "sstat unavailable"
