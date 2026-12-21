# %% imports and parameters
"""Figure S7f: Fi-NeMo hit QC, per-motif CWM similarity of positive and negative compendium motifs.

CWM similarity = similarity of the mean contribution of a motif's hits to its compendium CWM (Fi-NeMo report,
pipeline step 11). Motifs below 0.8 are dropped from the exported hits (step 12); the export's QC flags are
checked against the same threshold. Half violin, IQR box with the median, jittered points; n = motifs with hits.
"""

import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from chrombpnet_qc import (
    CONDITION,
    CWM_SIMILARITY_THRESHOLD,
    NEG_COLOR,
    POS_COLOR,
    SEED,
    apply_qc_style,
    half_violin,
    save_panel,
)
from paths import figures_dir
from telohaec_paths import PATHS

ANALYSIS = "FigureS7a_f_chrombpnet_qc"
STEM = "S7f_finemo_cwm_similarity"
save_plots = True

apply_qc_style()
out_dir = figures_dir(ANALYSIS)
rng = np.random.default_rng(SEED)

# %% load and check
# Fi-NeMo L1 penalty lambda; Fi-NeMo keeps hits with hit_similarity >= lambda
with open(PATHS["finemo_parameters"]) as f:
    finemo_lambda = json.load(f)["lambda_default"]
report = pd.read_csv(PATHS["finemo_report"], sep="\t")
report["posneg"] = report["motif_name"].str.extract(r"^(pos|neg)_patterns")[0]
assert report["posneg"].notna().all(), "Unexpected motif names in the Fi-NeMo report"
report["cluster_id"] = report["motif_name"].str.split(".").str[-1].astype(int)
report["pass_qc"] = report["cwm_similarity"] >= CWM_SIMILARITY_THRESHOLD
# the exported QC flags must follow the same threshold on the same report
annot = pd.read_csv(PATHS["motif_annotation"], sep="\t")
flag = f"pass_qc_telohaec_{CONDITION}"
report = report.merge(
    annot[["cluster_id", "motif_label", flag]], on="cluster_id", how="left"
)
n_mismatch = int((report["pass_qc"] != report[flag].astype(bool)).sum())
assert n_mismatch == 0, f"{n_mismatch} motifs differ from the step 12 export QC flags"
for sign in ["pos", "neg"]:
    sub = report[report["posneg"] == sign]
    print(
        f"{sign}: {len(sub)} motifs, {int(sub['cwm_similarity'].isna().sum())} without hits, "
        f"{int(sub['pass_qc'].sum())} pass, median {sub['cwm_similarity'].median():.3f}"
    )

# %% plot
fig, ax = plt.subplots(figsize=(4, 5))
for xi, (sign, color) in enumerate([("pos", POS_COLOR), ("neg", NEG_COLOR)]):
    vals = report.loc[
        (report["posneg"] == sign) & report["cwm_similarity"].notna(), "cwm_similarity"
    ].to_numpy()
    half_violin(ax, xi, vals, color, rng)
    ax.text(xi, 1.02, f"n={len(vals)}", ha="center", va="bottom", fontsize=14)
ax.axhline(
    CWM_SIMILARITY_THRESHOLD,
    color="black",
    lw=1,
    ls="--",
    label=f"Threshold = {CWM_SIMILARITY_THRESHOLD}",
)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Positive", "Negative"])
ax.set_xlim(-0.5, 1.5)
ax.set_ylim(0, 1.17)
ax.set_yticks(np.arange(0, 1.01, 0.2))
ax.set_ylabel("CWM similarity\n(mean of hits vs compendium CWM)")
ax.set_title(
    f"Fi-NeMo motif QC\n$\\lambda$ = {finemo_lambda} (hit similarity $\\geq$ {finemo_lambda})",
    pad=10,
)
ax.legend(frameon=False, fontsize=14, loc="lower left")
fig.tight_layout()
save_panel(
    fig,
    report[
        [
            "motif_name",
            "motif_label",
            "posneg",
            "num_hits_total",
            "cwm_similarity",
            "pass_qc",
        ]
    ],
    out_dir,
    STEM,
    save_plots,
)
plt.show()
