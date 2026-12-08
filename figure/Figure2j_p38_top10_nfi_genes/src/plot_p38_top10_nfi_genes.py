# %% imports and parameters
"""Figure 2j: the top 10 program 38 genes and their enhancer NFI sites.

Bars = P38 gene spectra score; dark grey = >= 1 scE2G-linked enhancer with an NFI_1 site, light grey = none;
n = enhancer NFI sites. Title = carrier-conditional test of NFI_1 in the top 300 P38 genes vs other carriers
(one-sided Mann-Whitney U, AUC; FDR over all program x motif tests).
Data: analysis/chrombpnet_telohaec/p38_nfi_motif_tests (steps 02, 03). Drawing: code/chrombpnet_telohaec/gene_bar.py.
"""

import os
import sys

import matplotlib.pyplot as plt
import pandas as pd

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from analysis_config import HYPOTHESES, MIN_CARRIERS, MOTIF_TESTS_ROOT
from gene_bar import plot_top_gene_bar
from locus_tracks import check_file
from paths import figures_dir
from waterfalls import STYLE, apply_style

ANALYSIS = "Figure2j_p38_top10_nfi_genes"
PROGRAM = 38
N_SHOWN = 10
save_plots = True

apply_style(STYLE["font_size"])
out_dir = figures_dir(ANALYSIS)
h = next(h for h in HYPOTHESES if h.program == PROGRAM)
motif, f = h.motifs[0], h.figures
tables = os.path.join(MOTIF_TESTS_ROOT, "tables")

# %% load
score_tests = pd.read_csv(
    check_file(os.path.join(tables, "motif_score_enrichment_all.tsv.gz")), sep="\t"
)
score_tests = score_tests[score_tests["setting"] == "primary"]
shown = pd.read_csv(
    check_file(os.path.join(tables, f"p{PROGRAM}_top{N_SHOWN}_genes.tsv")), sep="\t"
)
t = score_tests[(score_tests["program"] == PROGRAM) & (score_tests["motif"] == motif)]
test_text = (
    f"{motif}, top 300 vs other carriers:\nAUC {t['auc'].iloc[0]:.2f}, FDR {t['fdr'].iloc[0]:.1e}"
    if len(t)
    else f"{motif}: not tested\n(fewer than {MIN_CARRIERS} carriers)"
)
print(test_text)

# %% plot
plot_top_gene_bar(
    shown,
    test_text,
    PROGRAM,
    f.motif_name,
    f.motif_tag,
    os.path.join(out_dir, f"p{PROGRAM}_top{len(shown)}_genes_enhancer_{f.motif_tag}"),
    font_size=STYLE["font_size"],
    fig_size=STYLE["panel_size"],
    box_aspect=STYLE["box_aspect"],
    save_plots=save_plots,
)
plt.show()
