#%%
"""
Supplementary Figure 3 (program matching panels).
CPU vs GPU (A s14 vs C s14) program matching overlaid on CPU seed-to-seed (A s14 vs A s0),
every K, density threshold 2.0. Square panels, font 14.

The dt 2.0 version of analysis/100626_program_matching_cpu_gpu_vs_seed (that one is dt 0.2 and
only redraws tables). Here the matched diagonal is recomputed from
runs/<mode>/<run>/Inference/Inference.gene_spectra_score.k_<K>.dt_2_0.txt with
Core_plotting_Scripts Program_matching.compare_pairs (no per-pair heatmaps), then drawn with the
same draw_matched / draw_fraction helpers.

    cosine   matched-pair cosine over all shared genes; cutoffs 0.7 (solid) / 0.5 (dashed)
    top300   matched-pair shared genes among the top 300; cutoffs 150 / 75, chance line dashed

Interactive-friendly (#%% cell markers).

Output (figures/):
    matched_<metric>_square.{png,pdf,svg}
    fraction_<metric>_square.{png,pdf,svg}
    program_matching_<metric>_dt2_square.{png,pdf,svg}     both panels side by side
    program_matching_<metric>_dt2_diag_long.csv / _stats.csv
"""

import os
import sys

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code"))
from paths import BENCHMARKING, CORE_PLOTTING_SCRIPTS, figures_dir  # noqa: E402

sys.path.insert(0, CORE_PLOTTING_SCRIPTS)
import src  # noqa: E402
from src import plt  # noqa: E402
from Program_matching.plot import _seed_marker, compare_pairs, draw_fraction, draw_matched  # noqa: E402

OUT_DIR = figures_dir("FigureS3_program_matching")

#%% ---- config ----
RUNS = os.path.join(BENCHMARKING, "Result", "091126_cnmf_resource", "runs")
KS = (10, 20, 30, 40, 50, 80, 100, 150, 200)
DT = "2_0"
TOP_N = 300
FONT = 14
PANEL = 6.0                    # inches per square panel
FORMATS = ("png", "pdf", "svg")

# (comparison, seed label, run_a template, run_b template); colour follows mode_b
COMPARISONS = [
    ("A vs C", "14", ("A", "A_s14_K{k}"), ("C", "C_s14_K{k}")),
    ("A vs A", "14 vs 0", ("A", "A_s14_K{k}"), ("A", "A_s0_K{k}")),
]


def build_pairs():
    pairs = []
    for comp, seed, (ma, ta), (mb, tb) in COMPARISONS:
        for k in KS:
            a, b = ta.format(k=k), tb.format(k=k)
            pairs.append({"run_a": a, "run_b": b, "mode_a": ma, "mode_b": mb,
                          "seed": seed, "K": k, "comparison": comp,
                          "dir_a": os.path.join(RUNS, ma, a),
                          "dir_b": os.path.join(RUNS, mb, b)})
    return pairs


#%% ---- drawing ----
def _finish(ax):
    """Square box, 14 pt legend (the helpers hardcode 9), rotated K labels."""
    ax.set_box_aspect(1)
    leg = ax.get_legend()
    if leg is not None:
        handles, labels = ax.get_legend_handles_labels()
        ax.legend(handles, labels, frameon=False, fontsize=FONT, loc=leg._loc)
    for t in ax.get_xticklabels():
        t.set_rotation(45)
        t.set_ha("right")
        t.set_rotation_mode("anchor")
    ax.title.set_fontsize(FONT)


def draw(ax_m, ax_f, metric, stats, long):
    """Matched-value boxes on ax_m and fraction matched on ax_f; either may be None."""
    ks = sorted(long["K"].unique())
    comps = list(dict.fromkeys(long["comparison"]))
    markers = _seed_marker(long["seed"].unique())
    if metric == "cosine":
        hi, lo, unit = 0.7, 0.5, "cosine"
        m_kw = dict(ylabel="matched-pair cosine similarity",
                    ylim=(min(0.0, long["matched"].min() - 0.02), 1.02),
                    ref_lines=[(0.7, ":", None)])
    else:
        hi, unit = TOP_N / 2, "shared genes"
        lo = hi / 2
        chance = stats["chance_overlap"].iloc[0]
        m_kw = dict(ylabel=f"matched-pair shared genes (top {TOP_N})",
                    ylim=(0, TOP_N * 1.02),
                    ref_lines=[(hi, ":", f"cutoff {hi:g}"),
                               (chance, "--", f"chance {chance:.0f}")])
    if ax_m is not None:
        draw_matched(ax_m, long, ks, comps, markers, **m_kw)
        ax_m.set_title(f"1:1 matched programs, dt {DT.replace('_', '.')}", loc="left")
        _finish(ax_m)
    if ax_f is not None:
        draw_fraction(ax_f, long, ks, comps, markers, hi=hi, lo=lo, unit=unit)
        _finish(ax_f)


#%% ---- main ----
def run(metric):
    tag = "cosine" if metric == "cosine" else f"top{TOP_N}"
    pairs = build_pairs()
    print(f"### {tag}: {len(pairs)} pairs, dt {DT}")
    stats, long = compare_pairs(pairs, OUT_DIR, metric=metric, top_n=TOP_N, dt=DT,
                                heatmaps=False, formats=FORMATS)

    saved = []
    for name, tab in (("stats", stats), ("diag_long", long)):
        p = os.path.join(OUT_DIR, f"program_matching_{tag}_dt2_{name}.csv")
        tab.to_csv(p, index=False)
        saved.append(p)

    # separate square panels
    for name, which in (("matched", 0), ("fraction", 1)):
        fig, ax = plt.subplots(figsize=(PANEL, PANEL), constrained_layout=True)
        draw(ax if which == 0 else None, ax if which == 1 else None, metric, stats, long)
        saved += src.save_fig(fig, os.path.join(OUT_DIR, f"{name}_{tag}_square"), FORMATS)
        plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(2 * PANEL, PANEL), constrained_layout=True)
    draw(axes[0], axes[1], metric, stats, long)
    fig.suptitle("CPU vs GPU (A s14 vs C s14) and CPU seed 14 vs 0 (A s14 vs A s0)",
                 fontsize=FONT)
    saved += src.save_fig(fig, os.path.join(OUT_DIR, f"program_matching_{tag}_dt2_square"),
                          FORMATS)
    plt.close(fig)

    med = long.groupby(["comparison", "K"])["matched"].median().unstack("comparison")
    print(f"### {tag}: pairs compared = {len(stats)}; median matched value per K\n"
          f"{med.round(3).to_string()}")
    for p in saved:
        print(f"  {p}")


def main():
    for metric in ("cosine", "overlap"):
        run(metric)


if __name__ == "__main__":
    main()

# %%
