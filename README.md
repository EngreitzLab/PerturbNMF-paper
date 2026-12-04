# PerturbNMF-paper

Analysis code and figure sources for the **PerturbNMF** manuscript.

Pipeline: <https://github.com/EngreitzLab/PerturbNMF>

## Layout

```
analysis/   one folder per paper analysis (src/ + figures/)
  Figure2a_c_program_comparison/      2a, 2c  top-300 gene overlap, CPU vs GPU programs
  Figure2b_metric_comparison/         2b      evaluation metrics + runtime, 2021 CPU / 2026 CPU / 2026 GPU
  Figure2d_S4b_log2fc_scatter/        2d, S4b mean regulator log2FC, CPU vs GPU (6 selected / all 60 programs)
  Figure2e_log2fc_selected_targets/   2e      log2FC of selected targets across 6 GPU programs
  Figure2h_p38_regulators_waterfall/  2h      regulators of program 38
code/       shared helpers and path resolution
config/     external paths and shared parameters
data/       README documenting where input data lives (no raw data in git)
docs/       methods notes and decisions
```

## Environment

```bash
pixi install
```
