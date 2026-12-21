"""Step 02: enhancer motif enrichment in every program's top genes; all 60 programs x the tested motifs (step 01) in one pass.

Enhancers = scE2G-linked elements with isSelfPromoter False (igvf10 TeloHAEC-CRISPRi, threshold 0.177); a hit
counts when it lies fully inside the element. Two tests, each over all program x motif pairs:

1. Carrier-conditional Fi-NeMo score test (primary; same design as the ipsc-ec-chrombpnet
   analysis 2.tf_enrichment_in_programs.py). Per gene and motif, S = sum over hits in linked enhancers of
   hit_coefficient_global x scE2G Score. hit_coefficient_global is Fi-NeMo's primary hit score; Fi-NeMo fits all
   motifs jointly to the contribution scores, so each coefficient is the motif's share after the other motifs.
   Among carriers (S > 0): top-300 genes vs other genes, one-sided Mann-Whitney U; AUC = U / (n_fg n_bg); runs
   with >= MIN_CARRIERS in each group; BH over all tests. Specificity: the motif's AUC rank within the program
   and the program's rank among the non-technical programs.
   Sensitivity: MIN_CARRIERS 5 and 20.
   Hits: Fi-NeMo hits_unique.tsv (lambda 0.7), restricted to the exported QC-passing hits by joining to the IGV BED
   (chrom, start, end, strand, pattern), pos_patterns only, labels from the BED.
2. Adjusted presence test: presence of >= 1 hit in a linked enhancer, top-300 genes vs all other genes with >= 1
   linked enhancer, logistic regression adjusted for log1p(number of linked enhancers), log1p(linked enhancer kb)
   and log10(control-cell CP10K + 0.01); fitted when >= MIN_GENES_WITH_MOTIF top genes have the motif; BH over all
   fitted tests; unadjusted Fisher exact test with its own BH kept alongside.

Inputs: gene spectra, scE2G links, FiNeMo BED and hits_unique.tsv (telohaec_paths.py); motif list, expression
(analysis_config.py)
Outputs (tables/): motif_score_enrichment_all.tsv.gz (read by Figure 2j), program_motif_presence_tests.tsv.gz
"""

# %%
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from analysis_config import MOTIF_TESTS_ROOT

output_path = MOTIF_TESTS_ROOT
tables_path = os.path.join(output_path, "tables")
from analysis_config import (
    FDR_THRESHOLD,
    MIN_CARRIERS,
    N_TOP,
    TECHNICAL,
    load_motifs,
)
from locus_tracks import (
    check_file,
    load_finemo_bed,
    load_sce2g_links,
    positive_pattern_ids,
)
from motif_enrichment_sce2g import gene_motif_counts
from motif_tests import (
    COVARIATES,
    carrier_tests,
    fdr_where_tested,
    gene_enhancer_table,
    load_scored_hits,
    logit_or,
    score_tables,
)
from program_motif_genes import program_ranks
from telohaec_paths import PATHS

# Parameters
PRIMARY_SCORE = "hit_coefficient_global"
SENSITIVITY_MIN_CARRIERS = [5, 20]
MIN_GENES_WITH_MOTIF = 10  # top genes with the motif, for the adjusted presence model

os.makedirs(tables_path, exist_ok=True)

# %% Shared inputs
motifs = load_motifs()
spectra = pd.read_csv(check_file(PATHS["spectra"]), sep="\t", index_col=0)
spectra.index = spectra.index.astype(int)
links = load_sce2g_links(PATHS["sce2g"])
bed = load_finemo_bed(
    PATHS["finemo"], keep_patterns=positive_pattern_ids(PATHS["pattern_names"])
)
counts_by_type = gene_motif_counts(links, bed)
genes, counts = gene_enhancer_table(
    links, counts_by_type["enhancer"], set(spectra.columns), PATHS["nfib_pseudobulk_de"]
)
counts = counts.reindex(columns=motifs, fill_value=0)
print(
    f"{len(genes)} genes with >= 1 linked enhancer, {len(motifs)} motifs, {spectra.shape[0]} programs"
)

# %% 1. Carrier-conditional Fi-NeMo score test
score_cols = [PRIMARY_SCORE]
hits = load_scored_hits(
    PATHS["finemo_hits_scored"], PATHS["finemo"], motifs, score_cols
)
scores = score_tables(hits, links, set(spectra.columns), score_cols)
print(
    f"in the {len(motifs)} tested motifs {len(hits):,}; genes with >= 1 scored enhancer hit: {len(scores[PRIMARY_SCORE]):,}"
)
settings = [(PRIMARY_SCORE, MIN_CARRIERS, "primary")]
settings += [(PRIMARY_SCORE, k, f"min carriers {k}") for k in SENSITIVITY_MIN_CARRIERS]
results = []
for score, k, name in settings:
    t = carrier_tests(scores[score], spectra, motifs, k, N_TOP, TECHNICAL).assign(
        setting=name, score=score, min_carriers=k
    )
    results.append(t)
    print(
        f"{name}: {len(t):,} tests, {int((t['fdr'] < FDR_THRESHOLD).sum()):,} with FDR < {FDR_THRESHOLD}"
    )
results = pd.concat(results, ignore_index=True)
results.to_csv(
    os.path.join(tables_path, "motif_score_enrichment_all.tsv.gz"),
    sep="\t",
    index=False,
)

# %% 2. Adjusted presence test (and unadjusted Fisher)
presence = counts.gt(0).astype(int)
rows = []
for p in spectra.index:
    top = set(program_ranks(spectra, p)[0].index[:N_TOP])
    grp = pd.Series(genes.index.isin(top).astype(int), index=genes.index)
    n1, n0 = int(grp.sum()), int((grp == 0).sum())
    for m in motifs:
        y = presence[m]
        a, c = int(y[grp == 1].sum()), int(y[grp == 0].sum())
        fisher_or, fisher_p = stats.fisher_exact([[a, n1 - a], [c, n0 - c]])
        fit = (
            logit_or(y, grp, genes[COVARIATES])
            if a >= MIN_GENES_WITH_MOTIF
            else (np.nan,) * 4
        )
        rows.append(
            {
                "program": p,
                "motif": m,
                "n_top": n1,
                "fraction_top": a / n1,
                "fraction_other": c / n0,
                "fisher_or": fisher_or,
                "fisher_p": fisher_p,
                "adjusted_or": fit[0],
                "adjusted_or_ci_low": fit[1],
                "adjusted_or_ci_high": fit[2],
                "adjusted_p": fit[3],
            }
        )
presence_tests = pd.DataFrame(rows)
presence_tests["fisher_fdr"] = multipletests(
    presence_tests["fisher_p"], method="fdr_bh"
)[1]
presence_tests["adjusted_fdr"] = fdr_where_tested(presence_tests["adjusted_p"])
presence_tests["enriched_adjusted"] = (
    presence_tests["adjusted_fdr"] < FDR_THRESHOLD
) & (presence_tests["adjusted_or"] > 1)
presence_tests["enriched_unadjusted"] = (
    presence_tests["fisher_fdr"] < FDR_THRESHOLD
) & (presence_tests["fisher_or"] > 1)
presence_tests.to_csv(
    os.path.join(tables_path, "program_motif_presence_tests.tsv.gz"),
    sep="\t",
    index=False,
)
print(
    f"{int(presence_tests['adjusted_p'].notna().sum())} of {len(presence_tests)} presence models fitted"
)
