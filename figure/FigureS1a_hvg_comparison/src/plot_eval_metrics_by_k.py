#%%
"""
CPU (sk-cNMF) vs GPU (torch-cNMF batch) Stage-2 evaluation metrics across K,
mean +/- SD over 3 seeds -- one figure per evaluation category.

Source: the resource K sweep in $BENCHMARKING/Result/091126_cnmf_resource/runs
(2kG teloHAEC, 214,449 cells x 5,000 HVGs, 10 NMF iterations per K), each run
scored by the PerturbNMF Stage-2 evaluation pipeline:

    A : sk-cNMF, CPU, 1 core                  -> "CPU"
    C : torch-cNMF batch HALS, 1 x H100-80GB  -> "GPU"

    runs/<mode>/<mode>_s<seed>_K<k>/Evaluation/<k>_<thresh>/

Counting rules are the same as
analysis/eval_metrics_comparison/src/compare_eval_metrics_e8gpu_vs_2021cpu.py
(which mirrors Stage 3 k_selection_plots.py), applied to every K:

    GO terms     {k}_GO_term_enrichment.txt   Adjusted P-value <= 0.05, unique Term
    gene sets    {k}_geneset_enrichment.txt   Adjusted P-value <= 0.05, unique Term
    traits       {k}_trait_enrichment.txt     Adjusted P-value <= 0.05, unique Term
    regulators   {k}_perturbation_association_results_EC.txt
                                              adj_pval <= 0.05, unique target_name
    EV (Sum)     {k}_Explained_Variance_Summary.txt  'Sum'   (sum of per-program EV)
    EV (Total)   {k}_Explained_Variance_Summary.txt  'Total' (1 - Var(X-WH)/Var(X))

plus the two cNMF K-selection statistics from Stage-1 inference (one row per run):

    stability         Inference/Inference.k_selection_stats.df.npz  'silhouette'
    prediction error  same file, 'prediction_error'

These are the same numbers Stage 3 cNMF_k_selection.py plots (load_stablity_error_data
in A_Plotting/src/k_selection_plots.py reads this npz first). They come from
consensus(skip_density_and_return_after_stats=True): KMeans on ALL replicate spectra,
median spectra, usages refit on norm_counts -- no density filter, so no dt. (The npz's
local_density_threshold column says 0.5, but that is only the unused default argument.)

Error bars are SD across seeds; faint dots are the individual seeds.

Interactive-friendly (#%% cell markers).

Output (figures/):
    eval_by_k_<metric>.{png,pdf,svg}       one figure per category (8)
    eval_metrics_by_k_measurements.csv     one row per run x metric
    eval_metrics_by_k_summary.csv          per mode x K x metric: n, mean, sd
"""

import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")          # comment out if you want an interactive backend
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter

# Repo paths: walk up to the repo root (the dir holding config/paths.yaml).
_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
from paths import BENCHMARKING, figures_dir

OUT_DIR = figures_dir("FigureS1a_hvg_comparison", create=False)   # helper: only its own main() writes here

#%% ---- config ----
RUNS_ROOT = os.path.join(BENCHMARKING, "Result", "091126_cnmf_resource", "runs")
MODES = {"A": "CPU", "C": "GPU"}
LABELS = {"CPU": "cNMF(CPU), 1 core", "GPU": "PerturbNMF(GPU), batch"}
COLORS = {"CPU": "#e0623a", "GPU": "#3b3f9e"}
SEEDS = [0, 14, 42]
KS = [10, 20, 30, 40, 50, 80, 100, 150, 200]
SEL_THRESH = 0.2
CONDITION = "EC"               # obs['type'] is constant 'EC' in this dataset
PVAL = 0.05

GO_FILE = "{k}_GO_term_enrichment.txt"
GENESET_FILE = "{k}_geneset_enrichment.txt"
TRAIT_FILE = "{k}_trait_enrichment.txt"
PERTURBATION_FILE = "{k}_perturbation_association_results_{sample}.txt"
VARIANCE_FILE = "{k}_Explained_Variance_Summary.txt"
KSEL_FILE = os.path.join("Inference", "Inference.k_selection_stats.df.npz")

TERM_COL = "Term"
ENRICH_PVAL_COL = "Adjusted P-value"
PERTURB_PVAL_COL = "adj_pval"
PERTURB_TARGET_COL = "target_name"

# metric key -> (y label, title)
METRICS = {
    "go_terms": ("No. unique significant GO terms", "GO term enrichment"),
    "genesets": ("No. unique significant gene sets", "Gene set enrichment"),
    "traits": ("No. unique significant traits", "Trait enrichment (GWAS)"),
    "regulators": ("No. unique significant regulators", f"Perturbation association ({CONDITION})"),
    "explained_variance_sum": ("Explained variance,\nsum over programs", "Explained variance (Sum)"),
    "explained_variance_total": ("Explained variance, total", "Explained variance (Total)"),
    "stability": ("Stability (silhouette)", "Stability"),
    "prediction_error": ("Prediction error", "Prediction error"),
}

FIGSIZE = (3.2, 2.3)
DPI = 300

#%% ---- style: plain black axes, no grid (same as 101326_speed_resource_benchmark) ----
plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8,
    "axes.linewidth": 1.0,
    "axes.edgecolor": "black",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.major.width": 1.0,
    "ytick.major.width": 1.0,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "legend.frameon": False,
    "legend.fontsize": 6,
})


#%% ---- loaders ----
def run_dir(mode, seed, k):
    return os.path.join(RUNS_ROOT, mode, f"{mode}_s{seed}_K{k}")


def eval_dir(mode, seed, k):
    """runs/<mode>/<mode>_s<seed>_K<k>/Evaluation/<k>_<thresh with '.' -> '_'>."""
    return os.path.join(RUNS_ROOT, mode, f"{mode}_s{seed}_K{k}", "Evaluation",
                        "{}_{}".format(k, str(SEL_THRESH).replace(".", "_")))


def _files(k):
    return {
        "go_terms": GO_FILE.format(k=k),
        "genesets": GENESET_FILE.format(k=k),
        "traits": TRAIT_FILE.format(k=k),
        "regulators": PERTURBATION_FILE.format(k=k, sample=CONDITION),
        "variance": VARIANCE_FILE.format(k=k),
    }


def preflight():
    """Fail once, listing every missing input, instead of part-way through loading."""
    missing = []
    for mode in MODES:
        for seed in SEEDS:
            for k in KS:
                for f in _files(k).values():
                    path = os.path.join(eval_dir(mode, seed, k), f)
                    if not os.path.isfile(path):
                        missing.append(path)
                path = os.path.join(run_dir(mode, seed, k), KSEL_FILE)
                if not os.path.isfile(path):
                    missing.append(path)
    if missing:
        print(f"ERROR: {len(missing)} required evaluation file(s) not found:")
        for m in missing:
            print(f"  {m}")
        raise FileNotFoundError(f"{len(missing)} required evaluation file(s) missing.")


def count_unique_terms(path):
    """Distinct significant Terms across all programs; an empty file counts as 0."""
    if os.path.getsize(path) == 0:
        return 0
    df = pd.read_csv(path, sep="\t", usecols=[TERM_COL, ENRICH_PVAL_COL])
    return int(df.loc[df[ENRICH_PVAL_COL] <= PVAL, TERM_COL].nunique())


def count_unique_regulators(path):
    """Distinct targets with at least one significant program association."""
    df = pd.read_csv(path, sep="\t", usecols=[PERTURB_TARGET_COL, PERTURB_PVAL_COL])
    return int(df.loc[df[PERTURB_PVAL_COL] <= PVAL, PERTURB_TARGET_COL].nunique())


def load_k_selection_stats(path):
    """cNMF's k_selection_stats npz (pandas frame saved as data/index/columns), one row."""
    z = np.load(path, allow_pickle=True)
    df = pd.DataFrame(z["data"], index=z["index"], columns=z["columns"])
    return float(df["silhouette"].iloc[0]), float(df["prediction_error"].iloc[0])


def collect():
    """Tidy table: one row per (mode, seed, K, metric)."""
    rows = []
    for mode, device in MODES.items():
        for seed in SEEDS:
            for k in KS:
                d = eval_dir(mode, seed, k)
                f = _files(k)
                vals = {m: count_unique_terms(os.path.join(d, f[m]))
                        for m in ("go_terms", "genesets", "traits")}
                vals["regulators"] = count_unique_regulators(os.path.join(d, f["regulators"]))
                ev = pd.read_csv(os.path.join(d, f["variance"]), sep="\t")
                vals["explained_variance_sum"] = float(ev["Sum"].values[0])
                vals["explained_variance_total"] = float(ev["Total"].values[0])
                vals["stability"], vals["prediction_error"] = load_k_selection_stats(
                    os.path.join(run_dir(mode, seed, k), KSEL_FILE))
                for metric, v in vals.items():
                    rows.append({"mode": mode, "device": device, "seed": seed, "K": k,
                                 "metric": metric, "value": v})
                print(f"  loaded {mode}_s{seed}_K{k}", flush=True)
    return pd.DataFrame(rows)


def summarize(df):
    return (df.groupby(["metric", "device", "K"])["value"]
              .agg(n_seeds="size", mean="mean", sd="std", min="min", max="max")
              .reset_index())


#%% ---- plot ----
_SUPERSCRIPT = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def _auto_scale(values):
    """Power-of-ten scale for tiny/huge values (e.g. Total EV ~1e-9) -> (mult, label suffix)."""
    top = float(np.nanmax(np.abs(values)))
    if top == 0 or 0.01 <= top < 100_000:
        return 1.0, ""
    exp = int(np.floor(np.log10(top)))
    return 10.0 ** -exp, f" (× 10{str(exp).translate(_SUPERSCRIPT)})"


def plot_metric(df, summ, metric):
    ylabel, title = METRICS[metric]
    scale, suffix = _auto_scale(df.loc[df["metric"] == metric, "value"].to_numpy(float))

    fig, ax = plt.subplots(figsize=FIGSIZE, constrained_layout=True)
    # Nudge the two series apart on the log-K axis so their error bars do not overlap.
    nudge = {"CPU": 0.97, "GPU": 1.03}
    for dev in ("CPU", "GPU"):
        pts = df[(df["metric"] == metric) & (df["device"] == dev)]
        ax.scatter(pts["K"] * nudge[dev], pts["value"] * scale, s=5, color=COLORS[dev],
                   alpha=0.3, lw=0, zorder=2)
        s = summ[(summ["metric"] == metric) & (summ["device"] == dev)].sort_values("K")
        ax.errorbar(s["K"] * nudge[dev], s["mean"] * scale, yerr=s["sd"].fillna(0) * scale,
                    marker="o", ms=2.5, lw=1.0, color=COLORS[dev],
                    capsize=1.5, capthick=0.8, elinewidth=0.8,
                    label=LABELS[dev], zorder=3)

    ax.set_xscale("log")
    ax.xaxis.set_major_locator(FixedLocator(KS))
    ax.xaxis.set_major_formatter(FixedFormatter([str(k) for k in KS]))
    ax.xaxis.set_minor_locator(FixedLocator([]))
    ax.set_xlim(KS[0] * 0.85, KS[-1] * 1.15)
    ax.set_xlabel("K (number of programs)")
    ax.set_ylabel(ylabel + suffix)
    # Stability / prediction error are computed before density filtering -> no dt.
    no_dt = metric in ("stability", "prediction_error")
    ax.set_title(title if no_dt else f"{title}, dt {SEL_THRESH}", loc="left", fontsize=8)
    ax.legend(loc="best", handlelength=2.0)

    saved = []
    base = os.path.join(OUT_DIR, f"eval_by_k_{metric}")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{base}.{ext}", dpi=DPI if ext == "png" else None, bbox_inches="tight")
        saved.append(f"{base}.{ext}")
    plt.close(fig)
    return saved


#%% ---- main ----
def main():
    preflight()
    df = collect()
    summ = summarize(df)

    meas_path = os.path.join(OUT_DIR, "eval_metrics_by_k_measurements.csv")
    summ_path = os.path.join(OUT_DIR, "eval_metrics_by_k_summary.csv")
    df.to_csv(meas_path, index=False)
    summ.to_csv(summ_path, index=False)

    saved = []
    for metric in METRICS:
        saved += plot_metric(df, summ, metric)
    saved += [meas_path, summ_path]

    print(f"\nK = {KS}, seeds = {SEEDS}, density threshold = {SEL_THRESH}, "
          f"significance <= {PVAL}")
    for metric in METRICS:
        s = summ[summ["metric"] == metric]
        wide = s.pivot(index="K", columns="device", values=["mean", "sd", "n_seeds"])
        print(f"\n== {metric} ==")
        print(wide.to_string(float_format=lambda v: f"{v:.4g}"))

    print("\nSaved:")
    for p in saved:
        print(f"  {p}")


if __name__ == "__main__":
    main()

# %%
