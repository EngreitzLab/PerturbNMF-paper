"""Step 03 (data): motif sites in the top genes of each figure hypothesis, and the locus data for the locus plots.

For every hypothesis with figure settings (analysis_config.HYPOTHESES; currently P38 / NFI_1 only):
1. Top-300 genes by loading; FiNeMo sites of the motif (positive-pattern hits only) in all igvf10 TeloHAEC-CRISPRi
   scE2G-linked elements
   (program_motif_genes.py). Element type from scE2G isSelfPromoter (promoter = the gene's own promoter
   element, enhancer = every other linked element). Sites = distinct sites (overlapping calls of several patterns
   or both strands counted once), in total and per element type.
2. The top N_SHOWN genes by loading, flagged by >= 1 linked enhancer with a site (has_enhancer_<tag>): the
   bar-plot genes.
3. Locus data for the flagged bar-plot genes (nfi_locus_data.py): window = gene body + linked elements within
   PROXIMAL_BP + any linked element with a site; every QC-passing call of the motif in a shown element is a site
   (overlapping calls merged), including the gene's self-promoter element; per-site CWMs oriented to the hit
   strand (Figures.cwm_strand = "hit") and the compendium CWM of each calling pattern saved once in its (+)
   orientation. Site counts are asserted equal to the table of 1.

Inputs: telohaec_paths.py (spectra, scE2G links, FiNeMo BED, contribution, ATAC, peaks, CWMs, genome)
Outputs (tables/): p<program>_top300_<tag>_sites.tsv, p<program>_top10_genes.tsv, p<program>_locus_genes.tsv,
p<program>_<tag>_sites_locus_genes.tsv; data/p<program>/<GENE>/ (TSV / JSON per gene, read by Figure 2k and S7g-h)
"""

# %%
import os
import sys

import pandas as pd

_d = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
    _d = os.path.dirname(_d)
sys.path.insert(0, os.path.join(_d, "code", "chrombpnet_telohaec"))
from analysis_config import HYPOTHESES, MOTIF_TESTS_ROOT, N_TOP

output_path = MOTIF_TESTS_ROOT
tables_path = os.path.join(output_path, "tables")
data_path = os.path.join(output_path, "data")
from locus_tracks import check_file
from nfi_locus_data import prepare_nfi_locus
from program_motif_genes import top_gene_motif_sites, top_genes_table
from telohaec_paths import PATHS

# Parameters
N_SHOWN = 10
PROXIMAL_BP = (
    25_000  # linked elements within this distance of the gene body are always shown
)
LOCUS_PAD_BP = 3_000
SITE_PAD_BP = 4  # bases shown on each side of a site in the zooms
N_BINS_OVERVIEW = 800
SITE_COLUMNS = [
    "gene",
    "site",
    "element",
    "chrom",
    "site_start",
    "site_end",
    "strand",
    "n_calls",
    "hit_similarity",
    "hit_importance",
    "sce2g_score",
    "is_self_promoter",
    "cwm_pattern",
]

for key in ["spectra", "sce2g", "finemo", "contrib", "atac", "peaks", "gtf", "fasta"]:
    check_file(PATHS[key])
os.makedirs(tables_path, exist_ok=True)
spectra = pd.read_csv(PATHS["spectra"], sep="\t", index_col=0)

# %% One pass per figure hypothesis
for h in [h for h in HYPOTHESES if h.figures is not None]:
    f, prefix = h.figures, f"p{h.program}"
    tag, rank_col = f.motif_tag, f"p{h.program}_rank"
    print(f"\n{h.tf} / P{h.program}, sites of {h.motifs}")

    # 1-2. Top-300 sites and the bar-plot genes
    genes, _ = top_gene_motif_sites(
        spectra, h.program, h.motifs, tag, PATHS, n_top=N_TOP
    )
    genes.to_csv(
        os.path.join(tables_path, f"{prefix}_top{N_TOP}_{tag}_sites.tsv"),
        sep="\t",
        index=False,
    )
    genes, top_genes = top_genes_table(genes, h.program, tag, N_SHOWN)
    top_genes.to_csv(
        os.path.join(tables_path, f"{prefix}_top{N_SHOWN}_genes.tsv"),
        sep="\t",
        index=False,
    )
    print(
        f"{(genes[f'n_{tag}_sites'] > 0).sum()} of {N_TOP} top genes have >= 1 site in a linked element, "
        f"{genes[f'has_enhancer_{tag}'].sum()} in a linked enhancer"
    )
    print(
        top_genes[
            [
                "gene",
                rank_col,
                f"n_{tag}_sites",
                f"n_enhancer_{tag}_sites",
                f"n_promoter_{tag}_sites",
                f"has_enhancer_{tag}",
            ]
        ].to_string(index=False)
    )

    # 3. Locus data for the bar-plot genes with an enhancer site
    locus_genes = top_genes[top_genes[f"has_enhancer_{tag}"]].sort_values(rank_col)
    locus_genes[["gene", rank_col, f"n_enhancer_{tag}_sites", f"n_{tag}_sites"]].to_csv(
        os.path.join(tables_path, f"{prefix}_locus_genes.tsv"), sep="\t", index=False
    )
    all_sites = pd.concat(
        [
            prepare_nfi_locus(
                gene,
                PATHS,
                os.path.join(data_path, prefix),
                proximal_bp=PROXIMAL_BP,
                locus_pad_bp=LOCUS_PAD_BP,
                site_pad_bp=SITE_PAD_BP,
                n_bins_overview=N_BINS_OVERVIEW,
                motif_family=f.motif_name,
                motif_labels=f.locus_motif_labels,
                cwm_strand=f.cwm_strand,
            )
            for gene in locus_genes["gene"]
        ],
        ignore_index=True,
    )
    all_sites.to_csv(
        os.path.join(tables_path, f"{prefix}_{tag}_sites_locus_genes.tsv"),
        sep="\t",
        index=False,
    )
    # the locus figures must show the same sites as the bar-plot table counts
    n_locus = all_sites.groupby("gene").size()
    n_table = locus_genes.set_index("gene")[f"n_{tag}_sites"]
    mismatch = n_locus.reindex(n_table.index).fillna(0).astype(int) != n_table
    assert not mismatch.any(), f"Site counts differ for {list(n_table.index[mismatch])}"
    print(all_sites[SITE_COLUMNS].to_string(index=False))
