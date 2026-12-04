#%%
"""
K=60 evaluation metrics for three cNMF runs on the Helen teloHAEC 2kG library, plus the
inference runtime of the two 2026 runs.

    CPU2021  Schnitzler & Kang et al. 2021 sk-cNMF   Result/2021_CPU/Evaluation/60_0_2
    CPU2026  PerturbNMF sk-cNMF (CPU), converged     Result/080726_2kG_sk_60_coverge_recompiled/Evaluation/60_2_0
    GPU2026  PerturbNMF torch-cNMF (GPU), e8         Result/073126_2kG_torch_e8_64/Evaluation/60_2_0

Panels (left to right), layout follows the 2021-CPU-vs-GPU figure in
eval_metrics_comparison/ (compare_eval_metrics_e8gpu_vs_2021cpu.py), whose counting rules are
reused line for line:

    reconstruction error   ||X - W Hn^T||_F, NNLS usages   reconstruction_error.csv (run 01 first)
    explained variance     'Sum' of 60_Explained_Variance_Summary.txt (NNLS refit, all three runs)
    unique terms           GO / gene set enrichment, Adjusted P-value <= 0.05, unique Term
    unique regulators      60_perturbation_association_results_EC.txt, adj_pval <= 0.05, unique target_name
    inference runtime      2026 CPU and 2026 GPU from sacct (RUNTIME below); the 2021 CPU
                           run has no recorded runtime and is drawn as an "N/A" slot

Interactive-friendly (#%% cell markers).  `--example` draws it now with hatched placeholders
for inputs that are still running (outputs get an _EXAMPLE suffix).

Output: figures/eval_metrics_3way.{png,pdf,svg}, figures/comparison_metrics.csv, figures/runtime.csv
"""

import os
import sys
import argparse
import datetime
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
from paths import RESULT_E8GPU, RESULT_2021CPU, RESULT_SK_CPU_CONVERGE, figures_dir

OUT_DIR = figures_dir("Figure2b_metric_comparison")

#%% ---- config ----
K = 60
CONDITION = "EC"
PVAL = 0.05

RUNS = {                                   # run -> (Evaluation root, density threshold)
    "CPU2021": (os.path.join(RESULT_2021CPU, "Evaluation"), 0.2),
    "CPU2026": (os.path.join(RESULT_SK_CPU_CONVERGE, "Evaluation"), 2.0),
    "GPU2026": (os.path.join(RESULT_E8GPU, "Evaluation"), 2.0),
}
ORDER = ["CPU2021", "CPU2026", "GPU2026"]
LABELS = {
    "CPU2021": "Schnitzler & Kang, et al. (CPU, 2021)",
    "CPU2026": "PerturbNMF (CPU, 2026)",
    "GPU2026": "PerturbNMF (GPU, 2026)",
}
COLORS = {"CPU2021": "#cfcfcf", "CPU2026": "#9a9a9a", "GPU2026": "#606060"}

GO_FILE = "{k}_GO_term_enrichment.txt"
GENESET_FILE = "{k}_geneset_enrichment.txt"
PERTURBATION_FILE = "{k}_perturbation_association_results_{sample}.txt"
VARIANCE_FILE = "{k}_Explained_Variance_Summary.txt"
RECON_CSV = "reconstruction_error.csv"

# Inference wall time (factorization + consensus/refit), sacct ElapsedRaw in seconds.
# CPU2026: 10-task array, 24 cores per task; chunks hit walltime and resumed with
#   --skip_existing, so this sum also counts partial iterations lost at each timeout.
#   Arrays 38508309, 38642127, 38757435, 38886998, 39022110, 39457695, 40204510, 40506169,
#   40521362 (50 jobs) = 6,378,660 s; merge 40801332 = 53 s; refit/consensus 40801334 = 20,984 s.
# GPU2026: 1x A40, 4 cores. 37054735 (factorize, TIMEOUT at 24 h) = 86,402 s;
#   37275721 (resume + consensus) = 18,220 s.
RUNTIME = [
    {"run": "CPU2026", "step": "factorize", "seconds": 6_378_660, "jobs": "38508309,38642127,38757435,38886998,39022110,39457695,40204510,40506169,40521362"},
    {"run": "CPU2026", "step": "merge", "seconds": 53, "jobs": "40801332"},
    {"run": "CPU2026", "step": "consensus_refit", "seconds": 20_984, "jobs": "40801334"},
    {"run": "GPU2026", "step": "factorize", "seconds": 86_402, "jobs": "37054735"},
    {"run": "GPU2026", "step": "factorize_resume_consensus", "seconds": 18_220, "jobs": "37275721"},
]
RUNTIME_RUNS = ["CPU2026", "GPU2026"]     # runs with a measured runtime
# The 2021 run's Slurm records are not available; it keeps its slot in the runtime panel as "N/A".
RUNTIME_NA_RUNS = ["CPU2021"]

DPI = 600

# --example: draw the figure now, with placeholder values for inputs that are not ready yet.
# Placeholders are drawn hatched and labelled "ex."; the output gets an _EXAMPLE suffix.
EXAMPLE = False
PLACEHOLDER = {                            # (panel, run) -> value used when the input is missing
    ("reconstruction", "CPU2021"): 58_950.0,
    ("reconstruction", "CPU2026"): 58_950.0,
    ("reconstruction", "GPU2026"): 58_950.0,
    ("variance", "CPU2021"): 0.87,
    ("regulators", "CPU2026"): 170,
}
# Explained-variance files written before the NNLS refit landed (2026-10-13) use the old
# projection and are not comparable; in example mode they count as missing.
EV_NNLS_CUTOFF = datetime.datetime(2026, 10, 13)

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "legend.frameon": False,
    "legend.fontsize": 8,
})


#%% ---- loaders ----
def _eval_dir(run):
    root, thresh = RUNS[run]
    return os.path.join(root, "{}_{}".format(K, str(thresh).replace(".", "_")))


def preflight():
    missing = []
    for run in ORDER:
        for pat in (GO_FILE, GENESET_FILE, VARIANCE_FILE):
            missing.append(os.path.join(_eval_dir(run), pat.format(k=K)))
        missing.append(os.path.join(_eval_dir(run),
                                    PERTURBATION_FILE.format(k=K, sample=CONDITION)))
    missing.append(os.path.join(OUT_DIR, RECON_CSV))
    missing = [p for p in missing if not os.path.isfile(p)]
    if missing:
        print(f"ERROR: {len(missing)} required file(s) not found:")
        for m in missing:
            print(f"  {m}")
        raise FileNotFoundError(f"{len(missing)} required file(s) missing "
                                f"(reconstruction_error.csv comes from 01_compute_reconstruction_error.py).")


def count_unique_enrichment_terms(run, pattern):
    path = os.path.join(_eval_dir(run), pattern.format(k=K))
    if os.path.getsize(path) == 0:
        return 0
    df = pd.read_csv(path, sep="\t")
    return int(df.loc[df["Adjusted P-value"] <= PVAL, "Term"].nunique())


def count_unique_regulators(run):
    path = os.path.join(_eval_dir(run), PERTURBATION_FILE.format(k=K, sample=CONDITION))
    df = pd.read_csv(path, sep="\t")
    return int(df.loc[df["adj_pval"] <= PVAL, "target_name"].nunique())


def load_explained_variance(run):
    path = os.path.join(_eval_dir(run), VARIANCE_FILE.format(k=K))
    if datetime.datetime.fromtimestamp(os.path.getmtime(path)) < EV_NNLS_CUTOFF:
        raise FileNotFoundError(f"{path} predates the NNLS explained-variance refit")
    df = pd.read_csv(path, sep="\t")
    return float(df["Sum"].values[0])


def load_reconstruction_error(run):
    df = pd.read_csv(os.path.join(OUT_DIR, RECON_CSV)).set_index("run")
    return float(df.loc[run, "frobenius"])


def _value(panel, run, loader, *args):
    """loader(run, *args), or -- in example mode only -- the placeholder if the input is missing."""
    try:
        return loader(run, *args), False
    except (FileNotFoundError, KeyError) as e:
        if not EXAMPLE or (panel, run) not in PLACEHOLDER:
            raise
        print(f"  placeholder {panel}/{run}: {e}")
        return PLACEHOLDER[(panel, run)], True


def collect_metrics():
    specs = [
        ("reconstruction", "Reconstruction\nerror", load_reconstruction_error, ()),
        ("variance", "Explained\nvariance", load_explained_variance, ()),
        ("enrichment", "GO term\nenrichment", count_unique_enrichment_terms, (GO_FILE,)),
        ("enrichment", "Gene set\nenrichment", count_unique_enrichment_terms, (GENESET_FILE,)),
        ("regulators", "Regulators", count_unique_regulators, ()),
    ]
    rows = []
    for run in ORDER:
        for panel, metric, loader, args in specs:
            value, is_example = _value(panel, run, loader, *args)
            rows.append({"panel": panel, "metric": metric, "run": run, "value": value,
                         "placeholder": is_example})
    rt = pd.DataFrame(RUNTIME).groupby("run")["seconds"].sum() / 3600.0
    for run in ORDER:
        value = np.nan if run in RUNTIME_NA_RUNS else float(rt.loc[run])
        rows.append({"panel": "runtime", "metric": "Inference\nruntime", "run": run,
                     "value": value, "placeholder": False})
    df = pd.DataFrame(rows)
    df["sel_thresh"] = df["run"].map(lambda r: RUNS[r][1])
    return df


#%% ---- plotting ----
def _panel(ax, sub, runs, ylabel, fmt, scale=1.0, width=0.216):
    metrics = list(dict.fromkeys(sub["metric"]))
    offsets = {run: (i - (len(runs) - 1) / 2) * width for i, run in enumerate(runs)}
    top = 0.0
    for run in runs:
        r = sub[sub["run"] == run].set_index("metric").loc[metrics]
        s = r["value"] * scale
        x = np.arange(len(metrics)) + offsets[run]
        for xi, v, ph in zip(x, s.values, r["placeholder"].values):
            if np.isnan(v):                  # no value for this run: label the empty slot
                ax.annotate("N/A", xy=(xi, 0), xytext=(0, 2), textcoords="offset points",
                            fontsize=5.8, ha="center", va="bottom", color="#666666")
                continue
            ax.bar(xi, v, width=width, color=COLORS[run], zorder=3,
                   hatch="////" if ph else None, edgecolor="white" if ph else "none",
                   linewidth=0)
            ax.annotate(fmt(v) + ("\nex." if ph else ""), xy=(xi, v), xytext=(0, 2),
                        textcoords="offset points", fontsize=5.8, ha="center", va="bottom",
                        color="#b03030" if ph else "black")
        if s.notna().any():
            top = max(top, float(s.max()))
    ax.set_ylim(0, top * 1.2)
    ax.set_xticks(np.arange(len(metrics)))
    ax.set_xticklabels(metrics, fontsize=8)
    pad = 0.55 if len(metrics) == 1 else 0.6
    ax.set_xlim(-pad, len(metrics) - 1 + pad)
    ax.set_ylabel(ylabel, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="x", length=0, pad=4)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    return top


def plot_all(df, saved):
    fig, axes = plt.subplots(1, 5, figsize=(13.5, 3.3),
                             gridspec_kw={"width_ratios": [1, 1, 1.8, 1, 1], "wspace": 0.65})

    _panel(axes[0], df[df.panel == "reconstruction"], ORDER,
           "Reconstruction error (× 10$^3$)", lambda v: f"{v:.2f}", scale=1e-3)
    _panel(axes[1], df[df.panel == "variance"], ORDER,
           "Explained variance", lambda v: f"{v:.3f}")
    _panel(axes[2], df[df.panel == "enrichment"], ORDER,
           "# unique significant terms", lambda v: f"{v:.0f}")
    axes[2].yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    _panel(axes[3], df[df.panel == "regulators"], ORDER,
           "# unique significant regulators", lambda v: f"{v:,.0f}")
    axes[3].yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))

    rt = df[df.panel == "runtime"]
    top = _panel(axes[4], rt, ORDER, "Inference runtime (hours)",
                 lambda v: f"{v:,.0f}" if v >= 100 else f"{v:.1f}")
    v = rt.set_index("run")["value"]
    fold = v["CPU2026"] / v["GPU2026"]
    axes[4].set_ylim(0, top * 1.32)
    # centered over the 2026 CPU / GPU pair (bar offsets ±0.216 around x = 0)
    axes[4].annotate(f"{fold:.0f}× faster", xy=(0.108, top * 1.2), ha="center", va="bottom",
                     fontsize=7.5)

    handles = [plt.Rectangle((0, 0), 1, 1, color=COLORS[r]) for r in ORDER]
    fig.legend(handles, [LABELS[r] for r in ORDER], loc="lower left",
               bbox_to_anchor=(0.08, 0.9), ncol=1, fontsize=8, handlelength=2.5)

    caption = (
        f"K = {K}; density threshold 0.2 (2021 CPU) and 2.0 (2026 CPU, 2026 GPU). "
        f"Significance: FDR-adjusted p ≤ {PVAL}, counted once across all {K} programs.\n"
        "Reconstruction error = ‖X − WH‖_F and explained variance = Σ per-program variance "
        "explained, both with usages refit to norm_counts by NNLS.\n"
        "Runtime = summed Slurm wall time of factorization + consensus "
        "(CPU: 10 × 24-core jobs, includes work redone after walltime restarts; GPU: 1 × A40); "
        "N/A = runtime not recorded for the 2021 CPU run."
    )
    fig.text(0.08, -0.12, caption, fontsize=6.5, color="#444444", ha="left", va="top",
             linespacing=1.5)

    if EXAMPLE and df["placeholder"].any():
        fig.text(0.5, 1.02, "EXAMPLE — hatched bars (ex.) are placeholders, not results",
                 ha="center", va="bottom", fontsize=9, color="#b03030")

    base = os.path.join(OUT_DIR, "eval_metrics_3way" + ("_EXAMPLE" if EXAMPLE else ""))
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{base}.{ext}", dpi=DPI if ext == "png" else None, bbox_inches="tight")
        saved.append(f"{base}.{ext}")
    plt.close(fig)


#%% ---- main ----
def main():
    global EXAMPLE
    ap = argparse.ArgumentParser()
    ap.add_argument("--example", action="store_true",
                    help="fill inputs that are not ready with placeholders; writes *_EXAMPLE outputs")
    EXAMPLE = ap.parse_args().example

    if not EXAMPLE:
        preflight()
    saved = []
    df = collect_metrics()
    suffix = "_EXAMPLE" if EXAMPLE else ""
    df.to_csv(os.path.join(OUT_DIR, f"comparison_metrics{suffix}.csv"), index=False)
    pd.DataFrame(RUNTIME).to_csv(os.path.join(OUT_DIR, "runtime.csv"), index=False)
    saved += [os.path.join(OUT_DIR, f) for f in (f"comparison_metrics{suffix}.csv", "runtime.csv")]

    plot_all(df, saved)

    wide = (df.assign(metric=lambda d: d["metric"].str.replace("\n", " ", regex=False))
              .pivot(index="metric", columns="run", values="value").reindex(columns=ORDER))
    print(wide.to_string(float_format=lambda v: f"{v:,.4g}"))
    print("\nSaved:\n  " + "\n  ".join(saved))


if __name__ == "__main__":
    main()

# %%
