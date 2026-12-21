# P38 / NFI motif tests

Data behind Figure 2i–k and S7g–h: do NFI motifs in scE2G-linked enhancers mark the genes of program 38
(e8GPU K=60, density threshold 2.0), whose usage drops on NFIB knockdown?

Run (after the ChromBPNet pipeline and with `config/paths.local.yaml` filled in):

```bash
pixi run -e chrombpnet bash src/run_all.sh        # or PYTHON=/path/to/python bash src/run_all.sh
```

| Script | Purpose | Outputs |
|---|---|---|
| `src/01_motif_loading_correlation.py` | Per-gene enhancer motif signal (Σ hit importance × scE2G score over linked non-promoter elements); Pearson r with every program's loading; BH over all 1,920 program × motif tests | `tables/motif_signal_vs_loading_enhancer_v2.tsv`, `tables/tested_motifs.tsv` |
| `src/02_motif_enrichment.py` | Carrier-conditional Fi-NeMo score test (top-300 genes vs other carriers, one-sided Mann-Whitney U, AUC; BH) and covariate-adjusted presence test (logistic; enhancer number, enhancer kb, expression) | `tables/motif_score_enrichment_all.tsv.gz`, `tables/program_motif_presence_tests.tsv.gz` |
| `src/03_prepare_program_data.py` | NFI sites in the top-300 P38 genes, the top-10 bar-plot table, and per-gene locus data (links, hits, contribution, ATAC, peaks, CWMs) for the top-10 genes with an enhancer site | `tables/p38_*.tsv`, `data/p38/<GENE>/` |

Settings (hypothesis, technical programs, N_TOP = 300, MIN_CARRIERS = 10, FDR 0.05) are in
`code/chrombpnet_telohaec/analysis_config.py`; inputs in `code/chrombpnet_telohaec/telohaec_paths.py`.
Results and limitations: `CONCLUSIONS.txt`.

The locus data are committed, so the locus figures can be redrawn without the genome-scale inputs; `meta.json`
records input file names, not paths.
