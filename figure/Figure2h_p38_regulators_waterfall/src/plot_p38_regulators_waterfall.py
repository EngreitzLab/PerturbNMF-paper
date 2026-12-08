# %% imports and parameters
"""Figure 2h: regulators of program 38 (e8GPU K=60, dt 2.0).

Stage 2 association of each of the 2,426 perturbed genes with P38 (Mann-Whitney U on program usage, Storey q
over all 60 programs x 2,426 targets: the adj_pval column); y = -log10 FDR signed by the knockdown log2FC
(negative = knockdown lowers the program), genes ranked by it. Dark grey: FDR < 0.05; NFIB in bold.
Drawing: code/chrombpnet_telohaec/waterfalls.py (x axis 0.65 times the y axis, legend under the x label).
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
from analysis_config import FDR_THRESHOLD, HYPOTHESES
from locus_tracks import check_file
from paths import figures_dir
from telohaec_paths import PATHS
from waterfalls import (
    REG_COLUMNS,
    STYLE,
    apply_style,
    draw_regulator_panel,
    regulator_table,
    save_figure,
)

ANALYSIS = "Figure2h_p38_regulators_waterfall"
PROGRAM = 38
N_REGULATORS = 2426
save_plots = True

apply_style(STYLE["font_size"])
out_dir = figures_dir(ANALYSIS)
h = next(h for h in HYPOTHESES if h.program == PROGRAM)
tf = h.tf.split(" ")[0]

# %% load and plot
association = pd.read_csv(check_file(PATHS["association"]), sep="\t")
regulators = association[association["program_name"] == PROGRAM]
assert len(regulators) == N_REGULATORS, "Unexpected regulator table"
reg, reg_label = regulator_table(regulators, tf, FDR_THRESHOLD)
print(
    f"P{PROGRAM}: {len(reg)} targets, {int(reg['significant'].sum())} with FDR < {FDR_THRESHOLD}"
)

fig, ax = plt.subplots(1, 1, figsize=STYLE["panel_size"])
draw_regulator_panel(
    ax,
    reg,
    PROGRAM,
    reg_label,
    FDR_THRESHOLD,
    max_labels_per_side=h.figures.max_regulator_labels_per_side,
    extra_labels=h.figures.extra_regulator_labels,
)
save_figure(
    fig,
    reg[REG_COLUMNS],
    os.path.join(out_dir, f"p{PROGRAM}_regulators_waterfall"),
    save_plots,
)
plt.show()
