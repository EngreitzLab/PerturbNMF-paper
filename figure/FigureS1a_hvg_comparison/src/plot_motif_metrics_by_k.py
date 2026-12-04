#%%
"""
CPU (sk-cNMF) vs GPU (torch-cNMF batch) TF motif enrichment across K, mean +/- SD over
3 seeds -- the motif companion of plot_eval_metrics_by_k.py (same runs, loaders, style
and plot_metric; figures land in the same figures/ directory).

Source: {k}_motif_enrichment.txt in every runs/<mode>/<mode>_s<seed>_K<k>/Evaluation/<k>_0_2/,
rewritten 2026-10-22 by Stage-2 run_motif_enrichment.py (runner
$BENCHMARKING/Script/102226_submit_motif_telohaec_main.sh) on teloHAEC-CRISPRi chromatin:
MotifCompendium FIMO (promoters: strand-aware hg38 TSS-250..+50; enhancers: igvf10
teloHAEC-CRISPRi scE2G links, hg38) + teloHAEC-CRISPRi ChromBPNet Fi-NeMo hits (lambda 0.7,
same promoters / scE2G enhancers); Welch t-test, top 300 genes per program vs background;
BH FDR <= 0.05 ('significant' column). This replaces the 2026-10-14 HPAEC Fi-NeMo +
artery-EC links + ABC hg19 FIMO results (submit_motif_AC.sh) that the original
analysis/eval_metrics_by_k_cpu_vs_gpu/ plotted.

Counts per run (one row per run x metric):

    motifs               unique significant motifs (MotifCompendium clusters / Fi-NeMo
                         patterns, column 'tf'), any program, element type or source
    motif_families       unique significant 'motif_family' (KLF-SP_0, KLF-SP_1 -> KLF-SP);
                         collapses redundant clusters of one TF family. All sources and
                         element types together (Fi-NeMo patterns carry MotifCompendium
                         family names, so the union is over one vocabulary)
    programs_with_motif  fraction of programs with >= 1 significant motif
    families_<source>    motif_families for one source, promoters + enhancers combined
    families_<element>_<source>
                         motif_families restricted to one element type x motif source

Interactive-friendly (#%% cell markers).

Output (figures/):
    eval_by_k_<metric>.{png,pdf,svg}       one figure per metric (9)
    motif_metrics_by_k_measurements.csv    one row per run x metric
    motif_metrics_by_k_summary.csv         per device x K x metric: n, mean, sd
"""

import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_eval_metrics_by_k as base   # noqa: E402  (sets rcParams, paths, plot_metric)

#%% ---- config ----
MOTIF_FILE = "{k}_motif_enrichment.txt"
MOTIF_COLS = ["program", "element_type", "motif_source", "tf", "motif_family", "significant"]
SUBSETS = [("promoter", "fimo"), ("enhancer", "fimo"), ("promoter", "finemo"), ("enhancer", "finemo")]
SUBSET_TITLES = {
    ("promoter", "fimo"): "promoters, FIMO",
    ("enhancer", "fimo"): "enhancers (scE2G), FIMO",
    ("promoter", "finemo"): "promoters, Fi-NeMo",
    ("enhancer", "finemo"): "enhancers (scE2G), Fi-NeMo",
}

MOTIF_METRICS = {
    "motifs": ("No. unique significant motifs", "Motif enrichment"),
    "motif_families": ("No. unique significant\nmotif families", "Motif families, all (FIMO + Fi-NeMo)"),
    "programs_with_motif": ("Fraction of programs with\n≥1 significant motif", "Motif enrichment"),
    "families_fimo": ("No. unique significant\nmotif families", "Motif families, FIMO (prom. + enh.)"),
    "families_finemo": ("No. unique significant\nmotif families", "Motif families, Fi-NeMo (prom. + enh.)"),
}
for el, src in SUBSETS:
    MOTIF_METRICS[f"families_{el}_{src}"] = ("No. unique significant\nmotif families",
                                             f"Motif families, {SUBSET_TITLES[(el, src)]}")
base.METRICS.update(MOTIF_METRICS)   # plot_metric looks labels up in base.METRICS


#%% ---- loaders ----
def motif_path(mode, seed, k):
    return os.path.join(base.eval_dir(mode, seed, k), MOTIF_FILE.format(k=k))


def preflight():
    missing = [motif_path(m, s, k) for m in base.MODES for s in base.SEEDS for k in base.KS
               if not os.path.isfile(motif_path(m, s, k))]
    if missing:
        print(f"ERROR: {len(missing)} motif enrichment file(s) not found:")
        for p in missing:
            print(f"  {p}")
        raise FileNotFoundError(f"{len(missing)} motif enrichment file(s) missing.")


def motif_counts(path):
    df = pd.read_csv(path, sep="\t", usecols=MOTIF_COLS)
    sig = df[df["significant"].astype(bool)]
    vals = {
        "motifs": sig["tf"].nunique(),
        "motif_families": sig["motif_family"].nunique(),
        "programs_with_motif": sig["program"].nunique() / df["program"].nunique(),
    }
    for src in ("fimo", "finemo"):
        vals[f"families_{src}"] = sig.loc[sig["motif_source"] == src, "motif_family"].nunique()
    for el, src in SUBSETS:
        sub = sig[(sig["element_type"] == el) & (sig["motif_source"] == src)]
        vals[f"families_{el}_{src}"] = sub["motif_family"].nunique()
    return vals


def collect():
    rows = []
    for mode, device in base.MODES.items():
        for seed in base.SEEDS:
            for k in base.KS:
                for metric, v in motif_counts(motif_path(mode, seed, k)).items():
                    rows.append({"mode": mode, "device": device, "seed": seed, "K": k,
                                 "metric": metric, "value": float(v)})
                print(f"  loaded {mode}_s{seed}_K{k}", flush=True)
    return pd.DataFrame(rows)


#%% ---- main ----
def main():
    preflight()
    df = collect()
    summ = base.summarize(df)

    meas_path = os.path.join(base.OUT_DIR, "motif_metrics_by_k_measurements.csv")
    summ_path = os.path.join(base.OUT_DIR, "motif_metrics_by_k_summary.csv")
    df.to_csv(meas_path, index=False)
    summ.to_csv(summ_path, index=False)

    saved = []
    for metric in MOTIF_METRICS:
        saved += base.plot_metric(df, summ, metric)
    saved += [meas_path, summ_path]

    print(f"\nK = {base.KS}, seeds = {base.SEEDS}, density threshold = {base.SEL_THRESH}, FDR <= 0.05")
    for metric in MOTIF_METRICS:
        s = summ[summ["metric"] == metric]
        wide = s.pivot(index="K", columns="device", values=["mean", "sd"])
        print(f"\n== {metric} ==")
        print(wide.to_string(float_format=lambda v: f"{v:.4g}"))

    print("\nSaved:")
    for p in saved:
        print(f"  {p}")


if __name__ == "__main__":
    main()

# %%
