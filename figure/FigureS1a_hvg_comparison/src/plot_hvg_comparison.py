#%%
"""
Supplementary Figure 1a.

GPU torch-cNMF (batch HALS, K=40) run on 5,000 vs 8,000 vs all 17,472 genes: every Stage-2 metric,
K-selection statistic, teloHAEC-CRISPRi motif metric and resource number, one
bar plot per metric (bar = mean, whisker = SD over seeds 0/14/42, dots = individual seeds).

Runs (same solver: halsvar batch, tol 1e-8, 1000 epochs, 10 iterations):
    5,000   $BENCHMARKING/Result/091126_cnmf_resource/runs/C/C_s<seed>_K40        (the K-sweep runs)
    8,000   $BENCHMARKING/Result/101226_cnmf_hvg_sweep/runs/C/C_hvg8000_s<seed>_K40
    all     $BENCHMARKING/Result/101226_cnmf_hvg_sweep/runs/C/C_hvgall_s<seed>_K40 (numhvgenes 17472)

Counting rules are those of analysis/102226_eval_metrics_by_k_cpu_vs_gpu (functions imported from
there): unique significant GO terms / gene sets / traits / regulators (adj p <= 0.05, dt 0.2), EV
Sum/Total, cNMF k_selection_stats silhouette / prediction error, motif counts from
{k}_motif_enrichment.txt (teloHAEC-CRISPRi chromatin, 102226_submit_motif_telohaec_main.sh).
The 5,000-gene EV was recomputed on 2026-10-22 (102226_submit_ev_C_hvg5000.sh); its 10-07 files
predated the per-program EV fix.
Resources: collect_resources.py (sacct wall time and MaxRSS, nvidia-smi peak VRAM) written to
figures/resources_{091126,101226}.csv.

Caveats when reading the plots:
- EV and prediction error are measured on each run's own gene matrix, so their values are not on a
  common scale across gene sets (more genes = a different, larger, lower-variance-per-gene matrix).
- GO / gene-set / trait tests use every gene in the library as background (use_loadings_gene=False),
  so the background is the same for all gene sets; what grows is the pool the top-300 genes come
  from. See analysis/110626_hvg_program_comparison_s14 for a rerun on an expressed-gene background.

Interactive-friendly (#%% cell markers).

Output (figures/):
    hvg_<metric>.{png,pdf,svg} + hvg_<metric>.csv   one figure per metric, 3 gene sets as bars
    hvg_comparison_measurements.csv                one row per run x metric
    hvg_comparison_summary.csv                     per metric x gene set: n, mean, sd, % vs 5,000
"""

import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
_d = HERE
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
from paths import BENCHMARKING, figures_dir  # noqa: E402

# counting rules, style and motif metrics, copied from the internal eval-by-K analysis
# (PerturbNMF-paper-internal analysis/102226_eval_metrics_by_k_cpu_vs_gpu) into this src/
sys.path.insert(0, HERE)
import plot_eval_metrics_by_k as base  # noqa: E402  (sets rcParams)
import plot_motif_metrics_by_k as motif  # noqa: E402  (adds the motif metrics to base.METRICS)

OUT_DIR = figures_dir("FigureS1a_hvg_comparison")

#%% ---- config ----
K = 40
SEEDS = [0, 14, 42]
SEL_THRESH = base.SEL_THRESH          # 0.2
RESULT = os.path.join(BENCHMARKING, "Result")
HVG_SETS = {   # key -> (axis label, legend label, run-dir pattern)
    "5000": ("5,000", "5,000 HVGs",
             os.path.join(RESULT, "091126_cnmf_resource", "runs", "C", "C_s{seed}_K40")),
    "8000": ("8,000", "8,000 HVGs",
             os.path.join(RESULT, "101226_cnmf_hvg_sweep", "runs", "C", "C_hvg8000_s{seed}_K40")),
    "all": ("all\n(17,472)", "all genes (17,472)",
            os.path.join(RESULT, "101226_cnmf_hvg_sweep", "runs", "C", "C_hvgall_s{seed}_K40")),
}
COLORS = {"5000": "#cfcfcf", "8000": "#9a9a9a", "all": "#606060"}   # greys, light -> dark (as Fig. 2b)
RESOURCE_CSVS = [os.path.join(OUT_DIR, "resources_091126.csv"), os.path.join(OUT_DIR, "resources_101226.csv")]

RESOURCE_METRICS = {
    "wall_h": ("Wall time (h)", "Runtime (inference job)"),
    "peak_vram_gb": ("Peak GPU memory (GB)", "Peak VRAM"),
    "peak_rss_gb": ("Peak host memory (GB)", "Peak host RAM (MaxRSS)"),
}
METRICS = {**base.METRICS, **RESOURCE_METRICS}   # base.METRICS already holds the motif metrics
NO_DT = {"stability", "prediction_error", *RESOURCE_METRICS}


#%% ---- loaders ----
def run_dir(hvg, seed):
    return HVG_SETS[hvg][2].format(seed=seed)


def eval_dir(hvg, seed):
    return os.path.join(run_dir(hvg, seed), "Evaluation", f"{K}_{str(SEL_THRESH).replace('.', '_')}")


def preflight():
    missing = []
    for hvg in HVG_SETS:
        for seed in SEEDS:
            d = eval_dir(hvg, seed)
            for f in list(base._files(K).values()) + [motif.MOTIF_FILE.format(k=K)]:
                if not os.path.isfile(os.path.join(d, f)):
                    missing.append(os.path.join(d, f))
            if not os.path.isfile(os.path.join(run_dir(hvg, seed), base.KSEL_FILE)):
                missing.append(os.path.join(run_dir(hvg, seed), base.KSEL_FILE))
    missing += [p for p in RESOURCE_CSVS if not os.path.isfile(p)]
    if missing:
        print(f"ERROR: {len(missing)} input file(s) not found:")
        for p in missing:
            print(f"  {p}")
        raise FileNotFoundError(f"{len(missing)} input file(s) missing.")


def load_resources():
    res = pd.concat([pd.read_csv(p) for p in RESOURCE_CSVS], ignore_index=True)
    return res.set_index("run_name")


def collect():
    res = load_resources()
    rows = []
    for hvg in HVG_SETS:
        for seed in SEEDS:
            d = eval_dir(hvg, seed)
            f = base._files(K)
            vals = {m: base.count_unique_terms(os.path.join(d, f[m])) for m in ("go_terms", "genesets", "traits")}
            vals["regulators"] = base.count_unique_regulators(os.path.join(d, f["regulators"]))
            ev = pd.read_csv(os.path.join(d, f["variance"]), sep="\t")
            vals["explained_variance_sum"] = float(ev["Sum"].values[0])
            vals["explained_variance_total"] = float(ev["Total"].values[0])
            vals["stability"], vals["prediction_error"] = base.load_k_selection_stats(
                os.path.join(run_dir(hvg, seed), base.KSEL_FILE))
            vals.update(motif.motif_counts(os.path.join(d, motif.MOTIF_FILE.format(k=K))))
            run_name = os.path.basename(run_dir(hvg, seed))
            r = res.loc[run_name]
            if r["state"] != "COMPLETED":
                raise ValueError(f"{run_name}: inference job state {r['state']}, resources not usable")
            vals.update({m: float(r[m]) for m in RESOURCE_METRICS})
            for metric, v in vals.items():
                rows.append({"hvg": hvg, "seed": seed, "run_name": run_name, "metric": metric, "value": float(v)})
            print(f"  loaded {run_name}", flush=True)
    return pd.DataFrame(rows)


def summarize(df):
    s = (df.groupby(["metric", "hvg"])["value"]
           .agg(n_seeds="size", mean="mean", sd="std", min="min", max="max").reset_index())
    ref = s[s["hvg"] == "5000"].set_index("metric")["mean"]
    s["pct_change_vs_5000"] = 100 * (s["mean"] / s["metric"].map(ref) - 1)
    order = {h: i for i, h in enumerate(HVG_SETS)}
    return s.sort_values(["metric", "hvg"], key=lambda c: c.map(order) if c.name == "hvg" else c)


#%% ---- plot ----
def plot_metric(df, summ, metric):
    ylabel, title = METRICS[metric]
    scale, suffix = base._auto_scale(df.loc[df["metric"] == metric, "value"].to_numpy(float))
    fig, ax = plt.subplots(figsize=base.FIGSIZE, constrained_layout=True)
    rng = np.random.default_rng(0)
    s = summ[summ["metric"] == metric].set_index("hvg")
    xs = np.arange(len(HVG_SETS))
    # bar = mean over seeds, whisker = SD, dots = individual seeds
    for x, hvg in zip(xs, HVG_SETS):
        sd = 0 if np.isnan(s.loc[hvg, "sd"]) else s.loc[hvg, "sd"]
        ax.bar(x, s.loc[hvg, "mean"] * scale, width=0.6, color=COLORS[hvg], lw=0,
               yerr=sd * scale, error_kw=dict(ecolor="#333333", elinewidth=0.9, capsize=2.5, capthick=0.8),
               zorder=2)
        pts = df[(df["metric"] == metric) & (df["hvg"] == hvg)]
        ax.scatter(x + rng.uniform(-0.12, 0.12, len(pts)), pts["value"] * scale, s=9, color="white",
                   edgecolors="#333333", linewidths=0.5, zorder=3)
    ax.set_xticks(xs)
    ax.set_xticklabels([HVG_SETS[h][0] for h in HVG_SETS])
    ax.set_xlim(-0.5, len(xs) - 0.5)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Genes used for cNMF (HVGs)")
    ax.set_ylabel(ylabel + suffix)
    ax.set_title(title if metric in NO_DT else f"{title}, dt {SEL_THRESH}", loc="left", fontsize=8)

    name = os.path.join(OUT_DIR, f"hvg_{metric}")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{name}.{ext}", dpi=base.DPI if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    df[df["metric"] == metric].merge(s.reset_index()[["hvg", "mean", "sd", "pct_change_vs_5000"]], on="hvg") \
        .to_csv(f"{name}.csv", index=False)
    return [f"{name}.{ext}" for ext in ("png", "pdf", "svg", "csv")]


#%% ---- main ----
def main():
    preflight()
    df = collect()
    summ = summarize(df)
    df.to_csv(os.path.join(OUT_DIR, "hvg_comparison_measurements.csv"), index=False)
    summ.to_csv(os.path.join(OUT_DIR, "hvg_comparison_summary.csv"), index=False)

    saved = []
    for metric in METRICS:
        saved += plot_metric(df, summ, metric)

    wide = summ.pivot(index="metric", columns="hvg", values=["mean", "pct_change_vs_5000"])
    wide = wide.reindex(columns=[(a, h) for a in ("mean", "pct_change_vs_5000") for h in HVG_SETS])
    with pd.option_context("display.width", 200, "display.max_rows", 100, "display.float_format", "{:.4g}".format):
        print(f"\nK = {K}, seeds = {SEEDS}, dt = {SEL_THRESH}; mean over seeds and % change vs 5,000 HVGs")
        print(wide.reindex(list(METRICS)).to_string())
    print(f"\nwrote {len(saved)} files to {OUT_DIR}")


if __name__ == "__main__":
    main()
