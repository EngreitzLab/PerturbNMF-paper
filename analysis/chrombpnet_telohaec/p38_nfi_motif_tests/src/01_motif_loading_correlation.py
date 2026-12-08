"""Step 01: Pearson r of enhancer motif signal (v2) vs program loading, all 60 programs x the tested FiNeMo motifs.

Enhancer motif signal v2 per gene (code/chrombpnet_telohaec/motif_loading_correlation.py; definitions of the
original teloHAEC motif analysis, build_gene_motif_signal_tables.py / run_weighted_motif_analyses.py): sum over
FiNeMo hits (positive patterns) fully inside the gene's scE2G-linked non-promoter elements of hit_importance x scE2G
Score, each gene-hit pair once with its maximum Score. Motifs with >= MIN_HITS gene-hit pairs are tested. Pearson r
vs the dt 2.0 loadings over all spectra genes; BH over all motif x program tests.
The table gives the motif set of the tests (analysis_config.load_motifs) and the motif waterfall of Figure 2i.

Inputs (code/chrombpnet_telohaec/telohaec_paths.py): finemo_hits_export, sce2g, spectra.
Outputs (tables/): motif_signal_vs_loading_enhancer_v2.tsv, tested_motifs.tsv
"""

# %%
import os
import sys

import pandas as pd

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from analysis_config import MOTIF_TESTS_ROOT

output_path = MOTIF_TESTS_ROOT
tables_path = os.path.join(output_path, "tables")
MIN_HITS = 50  # as in the original analysis: motifs with >= 50 gene-hit pairs in linked enhancers
N_PROGRAMS = 60
from analysis_config import MOTIF_CORRELATION_FILE
from locus_tracks import check_file
from motif_loading_correlation import enhancer_motif_signal, pearson_table
from telohaec_paths import CNMF_DT, PATHS

os.makedirs(tables_path, exist_ok=True)


def load_spectra(path):
    spectra = pd.read_csv(check_file(path), sep="\t", index_col=0)
    assert spectra.shape[0] == N_PROGRAMS, (
        f"Expected {N_PROGRAMS} programs, found {spectra.shape[0]}"
    )
    return spectra


# %% Motif signal per gene, universe = the spectra genes
spectra = load_spectra(PATHS["spectra"])
links = pd.read_csv(check_file(PATHS["sce2g"]), sep="\t", comment="#")
signal = enhancer_motif_signal(
    PATHS["finemo_hits_export"], links, spectra.columns, MIN_HITS
)
assert signal.shape[1] > 0, f"No motif has >= {MIN_HITS} gene-hit pairs"
assert spectra.columns.isin(signal.index).all(), "Signal table misses spectra genes"

# %% Table for the analysed run
table = pearson_table(spectra, signal)
assert len(table) == N_PROGRAMS * signal.shape[1], "Expected every program x motif"
table.to_csv(MOTIF_CORRELATION_FILE, sep="\t", index=False)
print(
    f"dt {CNMF_DT}: {signal.shape[1]} motifs x {N_PROGRAMS} programs = {len(table)} rows -> {MOTIF_CORRELATION_FILE}"
)

# %% Tested motifs with their gene-level coverage (for the methods and CONCLUSIONS)
tested = pd.DataFrame(
    {
        "motif": signal.columns,
        "genes_with_signal": (signal > 0).sum().to_numpy(),
        "signal_sum": signal.sum().to_numpy(),
    }
).sort_values("genes_with_signal", ascending=False)
tested.to_csv(os.path.join(tables_path, "tested_motifs.tsv"), sep="\t", index=False)
print(f"tested motifs: {', '.join(tested['motif'])}")
