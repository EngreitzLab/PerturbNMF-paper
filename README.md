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
  Figure2i_p38_motif_waterfall/       2i      enhancer motifs linked to program 38 (motif signal vs loading)
  Figure2j_p38_top10_nfi_genes/       2j      top 10 program 38 genes, NFI sites in linked enhancers, carrier test
  Figure2k_aebp1_nfi_locus/           2k      AEBP1 locus: scE2G links, ATAC, ChromBPNet contribution, NFI sites
  FigureS1a_hvg_comparison/           S1a     GPU K=40 on 5,000 / 8,000 / all genes: every metric + resources
  FigureS3_program_matching/          S3      program matching by K: CPU vs GPU over CPU seed vs seed (dt 2.0)
  FigureS7a_f_chrombpnet_qc/          S7a-f   ChromBPNet / TF-MoDISco / Fi-NeMo QC (depth, peaks, accuracy, seqlets, hits)
  FigureS7g_adamts18_nfi_locus/       S7g     ADAMTS18 locus, NFI sites
  FigureS7h_abi3bp_nfi_locus/         S7h     ABI3BP locus, NFI sites
analysis/   supporting analyses that produce data rather than a figure panel
  weissman_speed_benchmarking/        CPU sk-cNMF vs GPU torch-cNMF speed on Weissman K562 gwps (1.99M cells)
  chrombpnet_telohaec/                ChromBPNet pipeline on TeloHAEC-CRISPRi (pipeline/) and the P38 / NFI
                                      motif tests behind Figure 2i-k and S7g-h (p38_nfi_motif_tests/)
code/       shared helpers and path resolution (code/chrombpnet_telohaec: motif tests, tracks, plots)
config/     external paths and shared parameters (paths.local.yaml, gitignored, overrides paths.yaml)
data/       README documenting where input data lives (no raw data in git)
docs/       methods notes and decisions
```

## Environment

```bash
pixi install
```

ChromBPNet motif analyses and their figures (Figure 2h-k, S7) use the `chrombpnet` environment (defined in `pixi.toml`;
run `pixi lock` once to add it to `pixi.lock`):

```bash
cp config/paths.local.example.yaml config/paths.local.yaml   # fill in the /path/to/... inputs
pixi run -e chrombpnet python code/paths.py
pixi run -e chrombpnet bash analysis/chrombpnet_telohaec/p38_nfi_motif_tests/src/run_all.sh
```

See `analysis/chrombpnet_telohaec/README.md` for the pipeline and the inputs.
