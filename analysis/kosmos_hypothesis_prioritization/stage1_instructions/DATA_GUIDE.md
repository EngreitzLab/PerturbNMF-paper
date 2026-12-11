# Data guide

CRISPRi Perturb-seq in TeloHAEC cells: 214,449 cells, 35,949 guides against 2,426 targets
(genes, plus some regulatory elements and dual-gene "X-and-Y" targets). Gene expression was
decomposed with cNMF into K=60 programs. Two separately fitted factorizations of the same cells are
provided: e8gpu_* (primary) and cpu2021_* (secondary). Their program numbers do NOT correspond;
match programs by loadings before comparing.

## Association results
- e8gpu_evaluation_60_perturbation_association_results_EC.txt and
  cpu2021_evaluation_60_perturbation_association_results_EC.txt: one row per target x program.
  Columns: target_name, program_name, ref_mean, test_mean, log2FC, stat, pval, adj_pval.
  Mann-Whitney U test of program usage in cells carrying the target's guides vs cells carrying
  'negative-control' guides. log2FC > 0 means higher program usage in target-guide-associated cells than in negative-control-guide cells; it does not establish successful isolated gene-product loss or causation. adj_pval is a Storey
  q-value computed across all 145,560 target x program tests in the file.
- Control arms: 'negative-control' is the reference. 'safe-targeting' is tested as an ordinary
  target.


## Programs
- *_usages.txt: usage indexed by rows labeled GENE:GUIDE:CELLBARCODE. Verify whether rows
  represent unique biological cells or guide–cell assignments before counting cells or
  testing concordance. Parse available guide/promoter groups; do not assume these labels
  constitute a complete multi-guide assignment table. Per-guide descriptive analyses are
  possible only to the extent the row structure and metadata permit them.
- *_loadings.txt, *_gene_spectra_score.txt, e8gpu_spectra.txt, e8gpu_gene_spectra_tpm.txt: gene
  weights per program (score = specificity z-score; tpm = abundance).
- *_60_{GO_term,geneset,trait}_enrichment.txt: per-program enrichment of top genes.
- *_60_Explained_Variance*.txt: variance explained per program.

## Targets
- e8gpu_kd_efficiency.txt: knockdown efficiency (%) of each target's own transcript, vs
  'safe-targeting' cells. Missing for non-gene targets.
- e8gpu_targets_summary.tsv: per target: cells, significant programs, top correlated targets.
- e8gpu_target_corr_matrix.txt.gz: target x target Pearson correlation of 60-program log2FC
  vectors (perturbation similarity).
- e8gpu_specificity_score.txt: per target x program specificity score.

## External annotation
- opentargets_l2g.csv.gz: Open Targets locus-to-gene scores for GWAS traits.

## What the test does not account for
- One condition only (unstimulated). The association test does not condition on cell covariates
  (cell cycle, RNA content, batch) or on other guides carried by the same cell.

## Limits for mechanistic analysis
- This guide lists program usage/loadings and association summaries, not a raw per-cell
  expression count matrix. Check the actual upload inventory before proposing gene-level
  response analysis. A loading is not a gene-level perturbation response.
- Verify whether co-guide assignment metadata, cell covariates, batches, guide counts,
  promoter-level summaries and biological replicate information are actually supplied.
  If absent, checks that require them are not assessed, not failed.
- File dimensions, target cell counts and normalization should be verified against the
  actual files; contextual totals here are not a substitute for inspecting the inputs.

## Expected input inventory for these runs
The following filenames define the requested input set. At the start of a fresh run, verify which were actually uploaded; a listed filename is not proof that its contents are available. Use the exact filenames below, not inferred suffix variants. The fake-perturbation table is included for the diagnostic below; motif metadata is not an expected input.

- `e8gpu_evaluation_60_fake_perturbation_association_results_EC.txt`
- `cpu2021_evaluation_60_Explained_Variance.txt`
- `cpu2021_evaluation_60_Explained_Variance_Summary.txt`
- `cpu2021_evaluation_60_GO_term_enrichment.txt`
- `cpu2021_evaluation_60_geneset_enrichment.txt`
- `cpu2021_evaluation_60_perturbation_association_results_EC.txt`
- `cpu2021_evaluation_60_trait_enrichment.txt`
- `cpu2021_gene_spectra_score.txt`
- `cpu2021_loadings.txt`
- `cpu2021_usages.txt`
- `e8gpu_evaluation_60_Explained_Variance.txt`
- `e8gpu_evaluation_60_Explained_Variance_Summary.txt`
- `e8gpu_evaluation_60_GO_term_enrichment.txt`
- `e8gpu_evaluation_60_geneset_enrichment.txt`
- `e8gpu_evaluation_60_perturbation_association_results_EC.txt`
- `e8gpu_evaluation_60_trait_enrichment.txt`
- `e8gpu_gene_spectra_score.txt`
- `e8gpu_gene_spectra_tpm.txt`
- `e8gpu_kd_efficiency.txt`
- `e8gpu_loadings.txt`
- `e8gpu_specificity_score.txt`
- `e8gpu_spectra.txt`
- `e8gpu_target_corr_matrix.txt.gz`
- `e8gpu_targets_summary.tsv`
- `e8gpu_usages.txt`
- `mean_score_vs_enrichment_data.tsv`
- `opentargets_l2g.csv.gz`
- `program_top300_gene_EC_score.tsv`

## Optional uploaded fake-target null diagnostic
The inventory above defines the requested input set, not a prohibition on additional uploads. At run start, inspect every actual upload. If a file named `fake_perturbation_association_results` or an equivalent fake-target/null association table is supplied, document its actual filename, columns, fake-target identifiers, dimensions, test definitions and available null-construction metadata. Do not assume a particular filename, target count or that a `run=0` row is the whole null. An absent listed file is not assessed for work requiring it; an additional supplied file is not automatically invalid.

The historical described null used a `run` fake-target identifier and raw `pval` values. Its adjusted values appeared to be computed within each fake target's program tests, unlike the real table's experiment-wide correction. Verify the actual file; do not use fake `adj_pval` values as if comparable to real adjusted values.

Keep real significance at the supplied real-table `adj_pval < 0.05`. For a comparable real/fake factorization and test definition, let p_star be the largest real raw `pval` among those significant real pairs. Compute the fraction of valid fake-target raw `pval` values <= p_star, reporting numerator, denominator, missing/invalid-value handling and the source table. Multiply that fraction by the number of tested real target-program pairs to obtain an approximate expected null-positive COUNT under an all-real-tests-null assumption. This is not an empirical false discovery rate among the observed discoveries, nor a replacement significance threshold. If no real pair is significant, p_star is undefined; report that. Do not pool incomparable factorizations or assume independent fake tests.

Report limits from the null construction, dependence, sampling and test comparability. If essential information prevents interpretation, identify it and mark that interpretation not assessed; do not fabricate null construction. Execute and retain code for any calculated diagnostic. Do not use it to change candidate inclusion or ranking. If no fake table is supplied, mark this optional diagnostic not assessed, do not reconstruct or request a nonexistent required file, and continue. Safe-targeting remains a separate one-pseudo-target diagnostic, not a substitute fake null or estimate of global false-discovery rate.

## Count definitions and actual-label checks
The design totals above are supplied study metadata, not values to force onto every table. In the previous uploaded usage matrices, literal row-label parsing yielded 35,964 distinct middle guide fields and 2,620 distinct first target fields, whereas the design metadata states 35,949 guides and the association tables test 2,426 target labels. The reason for those differing definitions/filtering is not established here. Verify the actual inputs and report quantities with their definitions; do not silently replace design totals, deduce biological replication or invent a reconciliation. This discrepancy does not change the supplied association statistics or significance convention.
