"""Input paths of the TeloHAEC-CRISPRi ChromBPNet / motif analyses (values from config/paths.yaml).

PATHS maps a short key to one file. The ChromBPNet files sit at fixed places inside the pipeline run
folder (chrombpnet_telohaec_root = CHROMBPNET_ROOT of analysis/chrombpnet_telohaec/pipeline); the other
keys come straight from config/paths.yaml (override them in config/paths.local.yaml). Asking for an
unknown key, or for a listed file that does not exist, raises an error, so no analysis can read an input
outside this list, and a script only needs the inputs it uses.

Programs: e8GPU K=60 cNMF run, consensus density threshold 2.0 (CNMF_DT).
"""

import os
import sys

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
from paths import (
    CHROMBPNET_TELOHAEC_ROOT,
    GENCODE_GTF,
    GENOME_FASTA,
    NFIB_PSEUDOBULK_DE,
    RESULT_E8GPU,
    SCE2G_ATAC,
    SCE2G_LINKS,
)

CNMF_DT = "2_0"
FOLDS = ["0", "1", "2", "3", "4"]

_root = CHROMBPNET_TELOHAEC_ROOT
_results = os.path.join(_root, "telohaec", "results")
_export = os.path.join(_root, "perturbnmf_motif_hits")
_finemo = os.path.join(_results, "finemo_unified", "crispri_all")
_contrib = os.path.join(_results, "contrib_scores", "crispri")
_model_qc = os.path.join(_results, "plots", "full_model_qc")

_PATHS = {
    # Fi-NeMo hits exported for PerturbNMF (pipeline step 12) and their motif annotation
    "finemo_hits_export": os.path.join(_export, "motif_hits_telohaec_crispri.tsv.gz"),
    "motif_annotation": os.path.join(_export, "motif_annotation.tsv"),
    "finemo": os.path.join(_export, "motif_hits_telohaec_crispri_by_motif.bed.gz"),
    "pattern_names": os.path.join(_export, "motif_pattern_tfs.tsv"),
    # Fi-NeMo calls before export filtering (pipeline steps 10, 11)
    "finemo_hits_scored": os.path.join(_finemo, "hits_unique.tsv"),
    "finemo_motif_data": os.path.join(_finemo, "motif_data.tsv"),
    "finemo_report": os.path.join(_finemo, "finemo_report", "motif_report.tsv"),
    "finemo_parameters": os.path.join(_finemo, "parameters.json"),
    # motif compendium (step 09) and TF-MoDISco on the fold-averaged counts contributions (step 08)
    "modisco_h5": os.path.join(
        _root, "results", "compendium", "modisco_compiled", "modisco_compiled.h5"
    ),
    "modisco_counts_h5": os.path.join(_contrib, "modisco", "modisco_counts_results.h5"),
    # mean counts contribution of the 5 folds (step 07)
    "contrib": os.path.join(_contrib, "crispri_average_shaps.counts.bw"),
    # input peaks (step 01) and staged fragments (step 00)
    "peaks": os.path.join(
        _results, "preprocessing", "crispri_all_peaks_no_blacklist.bed"
    ),
    "chrombpnet_fragments": os.path.join(
        _root,
        "telohaec",
        "data",
        "fragments",
        "crispri_atac_fragments_main_chrs.tsv.gz",
    ),
    # bias-free model QC on the test chromosomes (step 04.1)
    "full_model_metrics": os.path.join(_model_qc, "model_metrics.tsv"),
    **{
        f"full_model_scatter_fold{f}": os.path.join(
            _model_qc, f"crispri_fold{f}_scatter_data.tsv"
        )
        for f in FOLDS
    },
    # scE2G run of the same pseudobulk
    "sce2g": SCE2G_LINKS,
    "atac": SCE2G_ATAC,
    # genome (the one ChromBPNet and Fi-NeMo ran on) and annotation
    "fasta": GENOME_FASTA,
    "gtf": GENCODE_GTF,
    # cNMF programs and Stage 2 perturbation tests
    "spectra": os.path.join(
        RESULT_E8GPU,
        "Inference",
        f"Inference.gene_spectra_score.k_60.dt_{CNMF_DT}.txt",
    ),
    "association": os.path.join(
        RESULT_E8GPU,
        "Evaluation",
        f"60_{CNMF_DT}",
        "60_perturbation_association_results_EC.txt",
    ),
    "nfib_pseudobulk_de": NFIB_PSEUDOBULK_DE,
}


class PathList(dict):
    """dict of listed inputs; a key that is not listed, or a listed file that does not exist, raises on access."""

    def __missing__(self, key):
        raise KeyError(
            f"'{key}' is not an analysis input; add it to {os.path.abspath(__file__)}"
        )

    def __getitem__(self, key):
        path = super().__getitem__(key)
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"{key}: {path} (set the input values in config/paths.local.yaml)"
            )
        return path


PATHS = PathList(_PATHS)
