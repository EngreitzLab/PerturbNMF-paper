#!/bin/bash
# dataset_config.sh - teloHAEC-CRISPRi (unstimulated) ChromBPNet run
# Copy to ${CHROMBPNET_ROOT}/telohaec/dataset_config.sh and replace every /path/to/... value.
# Sourced by config.sh.
#
# Inputs: fragments and peaks of the IGVF E2G uniformly processed scE2G run on igvf10
# telohaec_crispri (15,555 QC-filtered cells), so ChromBPNet, the scE2G links and the motif to
# program analyses all use the same cells. The Tn5 bias model is trained on this pseudobulk.

# Experiment parameters
peak_type="all"
datasets=( "crispri" )
bias_dataset="crispri"
folds=( "0" "1" "2" "3" "4" )

# scE2G run on igvf10 telohaec_crispri (read-only source, staged by step 00)
sce2g_root="/path/to/igvf10/telohaec_crispri"
# Pseudobulk fragments restricted to chr1-22, X, Y, M by scE2G; the input to
# scE2G's tagAlign and MACS2 peak calling (394,847,593 fragments, 15,555 cells)
sce2g_fragments="${sce2g_root}/fragments_filtered.tsv.gz"
# ABC candidate regions (MACS2 -> top 150k peaks, summit +/-250 bp, merged,
# blocklist removed, TSS500 added): 157,551 regions
sce2g_peaks="${sce2g_root}/Peaks/macs2_peaks.narrowPeak.sorted.candidateRegions.bed"

# Input data (inside DATASET_DIR, populated by 00.copy_and_prepare_data.sh)
fragments_path="${DATASET_DIR}/data/fragments"
# Chromosome splits of the 5 folds (ChromBPNet standard hg38 folds), shipped with the pipeline
folds_dir="${SCRIPT_DIR}/folds"

# Reference genome (hg38 analysis set, UCSC chr names; ENCODE blacklist)
genome_path="/path/to/genome"
genome_fa="${genome_path}/hg38.fa"
chrom_sizes="${genome_path}/hg38.chrom.sizes"
blacklist="${genome_path}/blacklist.bed.gz"
blacklist_slop="${genome_path}/blacklist_slop.bed"

# Bias model (step 03.0)
# bias_fallback=true: one array task per fold; train with the first bias
# threshold factor and move to the next one only if training fails.
# The factor that succeeded is written to
#   ${results_path}/bias_models/selection/fallback_fold_<fold>.txt
# Set BIAS_FALLBACK=false at submission to train one fixed factor per task
# (sweep mode; task = fold_idx * 3 + factor_idx, e.g. 0.6 on all folds:
#  BIAS_FALLBACK=false sbatch --array=1,4,7,10,13 03.0.train_bias_model.sh).
bias_fallback="${BIAS_FALLBACK:-true}"
bias_factors=( "0.5" "0.6" "0.7" )
bias_suffixes_sweep=( "_05" "_06" "_07" )

# Per-fold bias model used by 03.2 and 04.0.
# Chosen from the 0.5 / 0.6 / 0.7 sweep: 03.1 selects 0.7 on all folds (all WARN;
# non-peak counts r -0.22/-0.13/+0.07/-0.15/-0.02, peak counts r -0.37/-0.33/-0.34/-0.29/-0.35);
# the 03.2 Tn5 motif check confirmed the bias was removed in every fold.
declare -A fold_bias_suffix=(
    [0]="_07"
    [1]="_07"
    [2]="_07"
    [3]="_07"
    [4]="_07"
)

# Contribution head used in steps 06-08 (counts); override per run with
# SCORE_TYPES="profile" (space-separated) to average / convert the profile head
read -r -a score_types <<< "${SCORE_TYPES:-counts}"

# Fi-NeMo and MotifCompendium (override the defaults in config.sh)
finemo_alpha="0.7"                # Fi-NeMo lambda (0.6 / 0.7 / 0.8 tested on the original teloHAEC run)
motif_compendium_threshold="0.95"

# Export of hits for PerturbNMF (step 12)
export_dataset_label="telohaec_crispri"
export_min_cwm_similarity="0.8"
export_min_annotation_score="0.8"
export_overlap_bp="3"

# Machine-specific: MotifCompendium human database (MEME + metadata) and conda environments
ref_db_meme="/path/to/MotifCompendium-Database-Human.meme.txt"
motif_db_metadata="/path/to/MotifCompendium-Database-Human.metadata.tsv"
# CONDA_INIT="/path/to/conda/etc/profile.d/conda.sh"   # default: from `conda info --base`
# CONDA_ENV="chrombpnet"; finemo_conda="finemo"; motif_compendium_conda="motif_compendium"
