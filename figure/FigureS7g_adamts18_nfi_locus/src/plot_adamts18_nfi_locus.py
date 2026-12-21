# %% imports and parameters
"""Figure S7g: NFI sites at the ADAMTS18 locus, a top 10 program 38 gene with NFI sites in linked enhancers.

Overview, top to bottom: coordinates, genes, scE2G links from the ADAMTS18 TSS (colored by score), ATAC peaks
(scE2G-linked elements dark grey), ATAC, ChromBPNet contribution (counts head, mean of 5 folds), Fi-NeMo hits
colored by motif family, NFI sites (site numbers per element, n = sites in that element); below, one zoom per site
(per-base contribution and the compendium CWM of the calling pattern).
Data: analysis/chrombpnet_telohaec/p38_nfi_motif_tests/data/p38/ADAMTS18 (step 03); drawing:
code/chrombpnet_telohaec/nfi_locus_figure.py. Needs no genome-scale inputs.
"""

import os
import sys

import matplotlib.pyplot as plt

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from analysis_config import HYPOTHESES, MOTIF_TESTS_ROOT
from nfi_locus_figure import plot_nfi_locus
from paths import figures_dir
from waterfalls import STYLE, apply_style

ANALYSIS = "FigureS7g_adamts18_nfi_locus"
PROGRAM = 38
GENE = "ADAMTS18"
MAX_SITE_COLUMNS = 4
save_plots = True

apply_style(STYLE["font_size"])
out_dir = figures_dir(ANALYSIS)
h = next(h for h in HYPOTHESES if h.program == PROGRAM)

# %% plot
path = plot_nfi_locus(
    os.path.join(MOTIF_TESTS_ROOT, "data", f"p{PROGRAM}"),
    GENE,
    stem=f"p{PROGRAM}_{GENE.lower()}_{h.figures.motif_tag}_locus",
    plots_path=out_dir,
    max_site_columns=MAX_SITE_COLUMNS,
    font_size=STYLE["font_size"],
    save_plots=save_plots,
)
print(f"wrote {path}.pdf")
plt.show()
