# %% imports and parameters
"""Figure 2i: enhancer motifs linked to program 38.

Pearson r across 17,472 genes between enhancer motif signal (v2: sum over linked enhancers of Fi-NeMo hit
importance x scE2G score) and the P38 loading, for the 32 tested motif families; BH over all 60 programs x 32
motifs; y = -log10 FDR signed by r, motifs ranked by it. The top 3 motifs and NFI (NFIB family) are labelled.
Data: analysis/chrombpnet_telohaec/p38_nfi_motif_tests (step 01). Drawing: code/chrombpnet_telohaec/waterfalls.py.
"""

import os
import sys

import matplotlib.pyplot as plt

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from analysis_config import (
    FDR_THRESHOLD,
    HYPOTHESES,
    load_motif_correlations,
    load_motifs,
)
from paths import figures_dir
from waterfalls import (
    MOT_COLUMNS,
    STYLE,
    apply_style,
    draw_motif_panel,
    motif_table,
    save_figure,
)

ANALYSIS = "Figure2i_p38_motif_waterfall"
PROGRAM = 38
save_plots = True

apply_style(STYLE["font_size"])
out_dir = figures_dir(ANALYSIS)
h = next(h for h in HYPOTHESES if h.program == PROGRAM)

# %% load and plot
correlations = load_motif_correlations()
motifs = correlations[correlations["program"] == PROGRAM]
assert len(motifs) == len(load_motifs()), (
    "Motif table does not match the step 01 motif set"
)
mot, mot_label = motif_table(
    motifs, h.motifs[0], h.figures.highlight_motif_name, FDR_THRESHOLD
)

fig, ax = plt.subplots(1, 1, figsize=STYLE["panel_size"])
draw_motif_panel(
    ax, mot, PROGRAM, mot_label, h.figures.n_top_motif_labels, FDR_THRESHOLD
)
save_figure(
    fig,
    mot[MOT_COLUMNS],
    os.path.join(out_dir, f"p{PROGRAM}_motif_waterfall"),
    save_plots,
)
plt.show()
