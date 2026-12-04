#!/bin/bash
# Shared configuration for the CPU sk-cNMF speed run on Weissman K562 gwps.
# Sourced by every submit / helper script in this folder.
#
# Site-specific settings: override any of these in the environment before submitting, e.g.
#   export PROJECT=/path/to/project PERTURBNMF=/path/to/PerturbNMF
#   export SBATCH_PARTITION=<cpu partition>   # sbatch reads this; the scripts set no partition
#
# Goal: re-measure what Helen's 2023 cNMF runs (top-2000 HVGs, 1,989,578 cells) cost on one CPU
# core. Her logs and scratch worker dirs are gone, so the original runtimes are unrecoverable.
# Same gene set (Data/WeissmanK562gwps.overdispersed_genes.txt) and same solver as her
# nmf_idvrun_params.yaml; Ks and numiter follow the teloHAEC Benchmarking mode A, so rows here
# line up with that benchmark's A rows (214,449 cells x 5000 genes).

SCRIPT_DIR=${SCRIPT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
export PROJECT=${PROJECT:-/path/to/WeissmanK562_speed_project}   # holds Data/ and Result/
BENCH=${BENCH:-/path/to/teloHAEC/Benchmarking}                    # bench_seeds.py, collect_resources.py
PERTURBNMF=${PERTURBNMF:-/path/to/PerturbNMF}
SK_CNMF_REPO=${SK_CNMF_REPO:-/path/to/sk_cNMF}                    # only for provenance (git HEAD)
TORCH_CNMF_REPO=${TORCH_CNMF_REPO:-/path/to/torch-cnmf}           # only for provenance (git HEAD)
CONDA_SH=${CONDA_SH:-$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh}
export SCRIPT_DIR
SK_PIPELINE="$PERTURBNMF/src/Stage1_Inference/sk-cNMF/Slurm_Version/sk-cNMF_batch_inference_pipeline.py"

BENCH_ID=${BENCH_ID:-101326_cpu_hvg2000}
RESULT="$PROJECT/Result/$BENCH_ID"
DATA="$PROJECT/Data/WeissmanK562gwps.hvg2000.h5ad"
SMOKE_DATA="$PROJECT/Data/WeissmanK562gwps.hvg2000.10kcells.h5ad"
SEED_DIR="$PROJECT/Data/seeds"

# Same sorted K list as Benchmarking/Script/bench_seeds.py, so seeds_14_K{K}.npy match it.
KS=(10 20 30 40 50 80 100 150 200)
NUMITER=10               # Helen ran 100; 10 matches mode A. Per-replicate times scale linearly.
NUMHVGENES=2000          # == n_vars of the prepped file, so HVG selection is a no-op
SEL_THRESHS="0.2 2.0"

# Helen's nmf_idvrun_params.yaml: cd / tol 1e-4 / max_iter 1000 / random / frobenius.
# NEVER rely on the shipped default --tol 1e4 (stops every restart at iteration 10).
SK_SOLVER="--algo cd --tol 1e-4 --max_NMF_iter 1000 --init random --loss frobenius"

# Prepped file: var_names = Ensembl IDs, var.gene_name = symbols, obs.gem_group = lane.
DATA_KEYS="--gene_names_key gene_name --gene_id_key gene_id --categorical_key gem_group"

STEPS_SK="--run_factorize --run_refit --run_complie_annotation"   # sic: sk misspells it

HOST_THREADS=1   # 1-core baseline, as mode A

# Per-K wall-time limit for sbatch -t. Projection = mode A wall x ~3.7 (9.3x cells, 0.4x genes):
#   K10 ~12h, K20 ~32h, K30 ~2d, K40 ~2.2d, K50 ~2.9d, K80 ~5.6d, K100 ~7.8d, K150 ~12d, K200 ~17d.
# The CPU partition used capped jobs at 7 days, so K>=100 will most likely time out; --skip_existing lets a later,
# deliberate resubmit continue from the finished replicates.
declare -A TIME_LIMIT=(
    [10]=2-00:00:00 [20]=3-00:00:00 [30]=4-00:00:00 [40]=5-00:00:00 [50]=6-00:00:00
    [80]=7-00:00:00 [100]=7-00:00:00 [150]=7-00:00:00 [200]=7-00:00:00
)

# ---------------------------------------------------------------------------------------------
# GPU: torch-cNMF dataloader (Benchmarking mode F) -- X stays on the host and each batch is
# copied to the GPU per step. Same data, Ks and seed files as the CPU runs. Differences from
# Benchmarking F, on request: 100,000 cells/batch (vs 50,000), so 20 batches/epoch over
# 1,989,578 cells. tol 1e-7 and max_epoch 3000 as F; other minibatch knobs at pipeline defaults.
TORCH_PIPELINE="$PERTURBNMF/src/Stage1_Inference/torch-cNMF/Slurm_Version/torch_cnmf_inference_pipeline.py"
TORCH_SOLVER_DL="--algo halsvar --mode dataloader --tol 1e-7 --fp_precision float --minibatch_size 100000 --minibatch_max_epoch 3000"
STEPS_TORCH="--run_factorize --run_refit --run_compile_annotation"
HOST_THREADS_GPU=4   # = Benchmarking HOST_THREADS_F; capping to 1 measured 1.7x slower (bench_config.sh)

# gpu partition caps at 2 days. Projection = Benchmarking mode D wall x ~3.7 (D: K10 0.2h,
# K50 1.9h, K100 7h, K150 10h); dataloader adds host->GPU copies, so K>=150 may time out.
declare -A GPU_TIME_LIMIT=(
    [10]=04:00:00 [20]=08:00:00 [30]=12:00:00 [40]=1-00:00:00 [50]=1-00:00:00
    [80]=2-00:00:00 [100]=2-00:00:00 [150]=2-00:00:00 [200]=2-00:00:00
)

# 10 s sampling (Slurm's own accounting is 30 s). `memory.used` = VRAM occupancy;
# `utilization.memory` is bus bandwidth, NOT peak VRAM.
start_gpu_monitor() {
    local out="$1"
    nvidia-smi --query-gpu=timestamp,name,utilization.gpu,memory.total,memory.used \
               --format=csv,noheader -l 10 > "$out" 2>&1 &
    echo $!
}

# Must be called BEFORE python starts -- the BLAS libraries read these at load time.
set_host_threads() {
    local n="$1"
    export OMP_NUM_THREADS="$n" MKL_NUM_THREADS="$n" OPENBLAS_NUM_THREADS="$n" \
           NUMEXPR_NUM_THREADS="$n" VECLIB_MAXIMUM_THREADS="$n"
}

# PerturbNMF / sk_cNMF are editable installs outside this project. Record their HEADs so a
# timing number can always be traced back to a backend revision.
record_provenance() {
    local out="$1"
    {
        echo "bench_id=$BENCH_ID"
        echo "host=$(hostname)"
        echo "date=$(date -Is)"
        echo "slurm_job_id=${SLURM_JOB_ID:-none}"
        echo "slurm_time_limit=${SLURM_JOB_TIMELIMIT:-unset}"
        echo "omp_num_threads=${OMP_NUM_THREADS:-unset}"
        echo "slurm_cpus_per_task=${SLURM_CPUS_PER_TASK:-unset}"
        for repo in "$PERTURBNMF" "$SK_CNMF_REPO" "$TORCH_CNMF_REPO"; do
            echo "$(basename "$repo")_head=$(git -C "$repo" rev-parse --short HEAD 2>/dev/null || echo unknown)"
            echo "$(basename "$repo")_dirty=$(git -C "$repo" status --porcelain 2>/dev/null | wc -l)"
        done
    } > "$out"
}

# Live snapshot only; authoritative numbers come from sacct after the job ends
# (Benchmarking/Script/collect_resources.py). seff on a running job reports zeros.
report_resources() {
    echo "--- sstat: live peak RSS (final numbers: seff ${SLURM_JOB_ID:-<jobid>} after it ends) ---"
    sstat -j "${SLURM_JOB_ID:-0}.batch" --format=JobID%20,MaxRSS,AveRSS,MaxVMSize,AveCPU \
        2>/dev/null || echo "sstat unavailable (not in a batch step?)"
}
