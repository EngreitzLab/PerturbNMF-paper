# Weissman K562 gwps speed benchmark

CPU sk-cNMF (1 core) vs GPU torch-cNMF (dataloader, 100k cells/batch) on the Weissman K562
genome-wide Perturb-seq (1,989,578 cells x 2,000 overdispersed genes), K = 10-200, seed 14.

## Setup

All site-specific paths are read from the environment by `src/config.sh` (placeholders otherwise):

| Variable | What it points to |
|---|---|
| `PROJECT` | project root holding `Data/` (inputs, seeds) and `Result/` (runs) |
| `BENCH` | teloHAEC Benchmarking folder (`Script/bench_seeds.py`, `Script/collect_resources.py`) |
| `PERTURBNMF` | PerturbNMF checkout (Stage 1 inference + Stage 2 evaluation pipelines) |
| `SK_CNMF_REPO`, `TORCH_CNMF_REPO` | backend checkouts, recorded in provenance only |
| `CONDA_SH` | `conda.sh` hook (default: from `conda info --base`) |

No partition is set in the scripts; use `export SBATCH_PARTITION=...` (or `-p`) for your cluster.

## Steps (run from `src/`)

| Step | Script |
|---|---|
| Subset raw counts to the 2,000 genes | `mkdir -p logs && sbatch 00_prep_data.sh` |
| Per-K NMF seed files | `bash 01_make_seeds.sh 14` |
| Inference, one job per K | `bash submit_all.sh 14` (CPU) / `bash submit_all.sh 14 --gpu` (GPU) |
| Per-replicate times | `python 02_replicate_times.py --result_dir $PROJECT/Result/<run>` |
| Stage 2 evaluation | `sbatch submit_eval_A.sh` (CPU) / `sbatch submit_eval_F.sh` (GPU) |
| Cost per iteration vs gene count | `bash 04_gene_scaling_bench.sh` |

`03_add_guide_assignment.py` is called by the eval scripts to add the guide matrix to each h5mu.
