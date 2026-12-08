# ChromBPNet on TeloHAEC-CRISPRi, and the P38 / NFI motif tests

Two parts:

| Folder | What it does | Feeds |
|---|---|---|
| `pipeline/` | ChromBPNet (Tn5 bias + bias-free model, 5 folds) → contribution scores → TF-MoDISco → motif compendium → Fi-NeMo hits → motif-hit export | everything below |
| `p38_nfi_motif_tests/` | Motif signal vs program loading, carrier-conditional motif test, per-gene NFI site and locus data for program 38 | Figure 2i–k, S7g–h |

The ChromBPNet QC panels (Figure S7a–f) read the pipeline outputs directly
(`figure/FigureS7a_f_chrombpnet_qc/`).

Programs are the e8GPU K=60 cNMF run at density threshold 2.0 (`result_e8gpu` in
`config/paths.yaml`). Program 38 is the ECM / matrix program regulated by NFIB.

## Inputs

All external inputs are keys in `config/paths.yaml`. The ones added for this analysis have
`/path/to/...` placeholders; put the real values in `config/paths.local.yaml` (gitignored, template
`config/paths.local.example.yaml`) and check with `python code/paths.py`.

| Key | What |
|---|---|
| `chrombpnet_telohaec_root` | run folder of `pipeline/` (`CHROMBPNET_ROOT`): models, contributions, MoDISco, Fi-NeMo, export |
| `sce2g_links_telohaec_crispri` | scE2G enhancer-gene links of the same pseudobulk (threshold 0.177) |
| `sce2g_atac_telohaec_crispri` | normalized ATAC bigWig of the same pseudobulk (locus plots) |
| `genome_fasta_hg38`, `gencode_gtf_hg38` | genome (the one ChromBPNet ran on) and GENCODE v39 basic annotation |
| `nfib_pseudobulk_de` | NFIB knockdown vs negative-control pseudobulk DE; control-cell mean expression is a covariate |
| `result_e8gpu` (existing) | cNMF gene spectra scores (`Inference/`) and perturbation associations (`Evaluation/60_2_0/`) |

The files inside `chrombpnet_telohaec_root` that the analyses read are listed in
`code/chrombpnet_telohaec/telohaec_paths.py`.

## 1. ChromBPNet pipeline (`pipeline/`)

Bash + Python, one Slurm script per step. Outputs go to `CHROMBPNET_ROOT`, never into this repository.

```bash
export CHROMBPNET_ROOT=/path/to/chrombpnet_telohaec
mkdir -p ${CHROMBPNET_ROOT}/telohaec
cp pipeline/dataset_config.example.sh ${CHROMBPNET_ROOT}/telohaec/dataset_config.sh   # fill in /path/to/...
cd pipeline
export SBATCH_PARTITION=<cpu_partition>    # the scripts set no partition; use <gpu_partition> for GPU steps

bash 00.copy_and_prepare_data.sh                                  # stage scE2G fragments (symlink) and peaks
jid=$(sbatch --parsable 01.preprocess_peaks.sh) && sbatch --dependency=afterok:${jid} 02.preprocess_nonpeaks.sh
SBATCH_PARTITION=<gpu_partition> sbatch --array=0-4 03.0.train_bias_model.sh   # bias factor 0.5, then 0.6 / 0.7 on failure
bash 03.1.select_bias.sh                                          # pass / warn / fail tables; set fold_bias_suffix
SBATCH_PARTITION=<gpu_partition> sbatch 03.2.qc_selected_bias.sh # Tn5 motif check of the chosen bias models
SBATCH_PARTITION=<gpu_partition> sbatch 04.0.train_full_model.sh # then 04.1 (QC) and 04.2 (predictions)
SBATCH_PARTITION=<gpu_partition> sbatch 05.get_contrib_scores.sh
sbatch 06.average_contrib_scores.sh && sbatch 07.contribs_to_bigwig.sh
sbatch --partition=<partition> --qos=<long_qos> 08.run_modisco.sh   # up to 4 days
sbatch 09.cross_dataset_compendium.sh                             # compendium from the CRISPRi MoDISco only
SBATCH_PARTITION=<gpu_partition> sbatch 10.run_finemo_unified.sh && sbatch 11.postprocess_finemo.sh
sbatch 12.export_motif_hits_for_perturbnmf.sh                     # QC-filtered, annotated hits
```

| Step | Purpose |
|---|---|
| 00 | Stage fragments and candidate-region peaks of the scE2G run |
| 01, 02 | Peaks without blacklist; GC-matched non-peak background per fold |
| 03.0–03.2 | Tn5 bias model per fold (bias threshold factor 0.5, falling back to 0.6 / 0.7 if training fails), selection, Tn5 motif check |
| 04.0–04.2 | Bias-free ChromBPNet model per fold, QC (counts Pearson r, profile JSD, test chromosomes), predictions |
| 05–07 | Per-fold contribution scores (counts head), mean of 5 folds, bigWig |
| 08 | TF-MoDISco on the fold-averaged counts contributions |
| 09 | Motif compendium (MotifCompendium, Leiden similarity 0.95) |
| 10, 11 | Fi-NeMo hit calling on the compendium (lambda 0.7) and its report (CWM similarity per motif) |
| 12 | Export for PerturbNMF: motifs with CWM similarity ≥ 0.8, compendium annotation score ≥ 0.8, overlapping same-motif hits (> 3 bp) collapsed |

Run parameters used for the paper (all in `dataset_config.example.sh`): 5 standard hg38 folds
(`pipeline/folds/`), crispri pseudobulk only, bias factor 0.7 on every fold (all folds WARN in 03.1;
03.2 showed the Tn5 motifs removed), counts head, Fi-NeMo lambda 0.7.

Conda environments: `pipeline/envs/{chrombpnet,finemo,motif_compendium}.yml`
(`conda env create -f pipeline/envs/<name>.yml`); give their names or prefixes in `dataset_config.sh`
if they differ.

## 2. P38 / NFI motif tests (`p38_nfi_motif_tests/`)

See `p38_nfi_motif_tests/README.md`.

The GPU scripts load CUDA 11.5 / cuDNN 8.6 (and cairo / pango for the ChromBPNet reports) with Lmod
`ml` commands; adapt those lines to the module names of your cluster.
