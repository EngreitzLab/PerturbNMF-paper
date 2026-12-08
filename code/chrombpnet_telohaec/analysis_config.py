"""Shared settings of the P38 / NFI motif analyses: technical programs, the motif set and the figure list.

HYPOTHESES is the list of per-program figures (data from p38_nfi_motif_tests/src/03_prepare_program_data.py,
plots in figure/Figure2h-k and FigureS7g-h); adding a figure means adding one entry here.
Program numbers are those of the e8GPU K=60 run at density threshold 2.0 (telohaec_paths.CNMF_DT).
"""

import os
from dataclasses import dataclass, field

import pandas as pd

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MOTIF_TESTS_ROOT = os.path.join(
    REPO_ROOT, "analysis", "chrombpnet_telohaec", "p38_nfi_motif_tests"
)

# Technical programs (excluded from the program ranks of the motif tests): the technical programs of the
# original dt 0.2 classification, matched one-to-one to dt 2.0 by loading (Pearson r >= 0.9).
# dt 0.2 P56 has no dt 2.0 match; dt 2.0 P13 (NEAT1, MALAT1, XIST), P17 and
# P21 have no dt 0.2 match and are not classified
TECHNICAL_DT2_0 = [
    2,
    3,
    5,
    7,
    9,
    11,
    12,
    15,
    26,
    28,
    35,
    43,
    44,
    47,
    48,
    49,
    50,
    52,
    53,
    55,
    59,
]
TECHNICAL = TECHNICAL_DT2_0
N_TOP = 300  # top genes per program by loading
MIN_CARRIERS = 10  # carrier score test: minimum carriers among the top genes and among the other genes
FDR_THRESHOLD = 0.05

# Pearson r of enhancer motif signal (v2) vs program loading, all 60 programs x the tested FiNeMo motifs
# (p38_nfi_motif_tests/src/01_motif_loading_correlation.py)
MOTIF_CORRELATION_FILE = os.path.join(
    MOTIF_TESTS_ROOT, "tables", "motif_signal_vs_loading_enhancer_v2.tsv"
)


@dataclass
class Figures:
    """Settings of the per-program figures (waterfalls, top-gene bar plot, locus plots)."""

    motif_tag: str  # short tag in column and file names, e.g. "nfi"
    motif_name: str  # display name, e.g. "NFI"
    highlight_motif_name: str  # bold label in the motif waterfall
    # exact FiNeMo labels for the locus sites; None = select by the motif_name family
    locus_motif_labels: list | None
    # orientation of the per-site CWMs saved with the locus data: "hit" = hit strand (matches the reference
    # sequence), "+" = pattern orientation; the figure draws the compendium CWM once per pattern in its (+) orientation
    cwm_strand: str = "hit"
    n_top_motif_labels: int = 3
    # None = label every significant regulator
    max_regulator_labels_per_side: int | None = None
    extra_regulator_labels: list = field(default_factory=list)


@dataclass
class Hypothesis:
    tf: str  # perturbed TF highlighted in the regulator waterfall
    program: int
    motifs: list  # FiNeMo label(s); the first is the one drawn
    figures: Figures | None = None

    @property
    def stem(self):
        return self.tf.split(" ")[0].lower()


# dt 2.0 program numbers (P38 = dt 0.2 P34, loading r 0.998)
HYPOTHESES = [
    Hypothesis(
        "NFIB",
        38,
        ["NFI_1"],
        Figures("nfi", "NFI", "NFI (NFIB family)", locus_motif_labels=None),
    ),
]


def load_motif_correlations():
    """All-program motif correlation table (60 programs x the tested motifs), checked for completeness."""
    table = pd.read_csv(MOTIF_CORRELATION_FILE, sep="\t")
    assert (table["element_type"] == "enhancer").all() and (
        table["version"] == "v2"
    ).all(), "Expected enhancer v2 rows only"
    assert not table.duplicated(["program", "motif"]).any(), "Duplicate program x motif"
    return table


def load_motifs():
    """The tested FiNeMo motif labels (sorted): motifs with >= MIN_HITS gene-hit pairs in step 01."""
    table = load_motif_correlations()
    motifs = sorted(table["motif"].unique())
    assert motifs, "No tested motifs in the step 01 table"
    assert len(table) == 60 * len(motifs), (
        "Step 01 table is not 60 programs x every motif"
    )
    return motifs
