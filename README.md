# PerturbNMF-paper

Analysis code and figure sources for the **PerturbNMF** manuscript.

Pipeline: <https://github.com/EngreitzLab/PerturbNMF>

## Layout

```
figure/     one folder per paper figure panel (src/ + figures/)
  Figure2a_c_program_comparison/      2a, 2c  top-300 gene overlap, CPU vs GPU programs
  Figure2b_metric_comparison/         2b      evaluation metrics + runtime, 2021 CPU / 2026 CPU / 2026 GPU
  Figure2d_S4b_log2fc_scatter/        2d, S4b mean regulator log2FC, CPU vs GPU (6 selected / all 60 programs)
  Figure2e_log2fc_selected_targets/   2e      log2FC of selected targets across 6 GPU programs
  Figure2h_p38_regulators_waterfall/  2h      regulators of program 38
  FigureS1a_hvg_comparison/           S1a     GPU K=40 on 5,000 / 8,000 / all genes: every metric + resources
  FigureS3_program_matching/          S3      program matching by K: CPU vs GPU over CPU seed vs seed (dt 2.0)
analysis/   supporting analyses that produce data rather than a figure panel
  weissman_speed_benchmarking/        CPU sk-cNMF vs GPU torch-cNMF speed on Weissman K562 gwps (1.99M cells)
  kosmos_hypothesis_prioritization/   Kosmos prompts and instructions (discovery and comparison stages; Figure 2g)
code/       shared helpers and path resolution
config/     external paths and shared parameters
data/       README documenting where input data lives (no raw data in git)
docs/       methods notes and decisions
```

## Environment

```bash
pixi install
```
