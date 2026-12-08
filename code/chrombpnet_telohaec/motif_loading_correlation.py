"""Enhancer motif signal per gene and its Pearson correlation with program loadings (p38_nfi_motif_tests step 01).

Same definitions as the original teloHAEC motif analysis (build_gene_motif_signal_tables.py and run_weighted_motif_analyses.pearson_all)
(chrombpnet/PerturbNMF-paper-internal_0229e0f/analysis/tf_motif_validation/src):
- hits: exported FiNeMo hits of the positive patterns;
- enhancers: scE2G links with ElementClass != "promoter"; a hit counts for a gene when it lies fully inside an
  element linked to the gene, once per (gene, hit), weighted by the maximum scE2G Score over those elements;
- v2 signal = sum over the gene's hits of hit_importance x scE2G Score; motifs with >= min_hits (gene, hit) pairs;
- Pearson r of the signal vs the loading over all spectra genes (zero signal where a gene has no linked element),
  two-sided t-test p, BH over all motif x program tests.
"""

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from locus_tracks import check_file, hits_in_elements


def enhancer_motif_signal(hits_file, links, genes, min_hits):
    """Gene x motif v2 signal table over genes (rows in the given order), motifs with >= min_hits gene-hit pairs."""
    hits = pd.read_csv(
        check_file(hits_file),
        sep="\t",
        usecols=["#chrom", "start", "end", "motif_label", "posneg", "hit_importance"],
    ).rename(columns={"#chrom": "chrom"})
    hits = hits[hits["posneg"] == "pos"].reset_index(drop=True)
    enh = links[links["ElementClass"] != "promoter"].reset_index(drop=True)
    elements = enh.rename(
        columns={"ElementChr": "chrom", "ElementStart": "start", "ElementEnd": "end"}
    )[["chrom", "start", "end"]]
    pairs = hits_in_elements(hits, elements)
    gene_hits = (
        pd.DataFrame(
            {
                "gene": enh.loc[pairs["element_index"], "GeneSymbol"].to_numpy(),
                "hit_index": pairs["hit_index"].to_numpy(),
                "weight": enh.loc[pairs["element_index"], "Score"].to_numpy(),
            }
        )
        .groupby(["gene", "hit_index"], as_index=False)["weight"]
        .max()
    )
    gene_hits["motif"] = hits.loc[gene_hits["hit_index"], "motif_label"].to_numpy()
    gene_hits["v2"] = (
        hits.loc[gene_hits["hit_index"], "hit_importance"].to_numpy()
        * gene_hits["weight"]
    )
    signal = gene_hits.pivot_table(
        index="gene", columns="motif", values="v2", aggfunc="sum", fill_value=0
    )
    n_pairs = gene_hits[gene_hits["gene"].isin(genes)].groupby("motif").size()
    kept = sorted(n_pairs.index[n_pairs >= min_hits])
    print(
        f"gene-hit pairs {len(gene_hits):,}; genes with >= 1 hit {gene_hits['gene'].nunique():,}; "
        f"motifs with >= {min_hits} pairs {len(kept)}"
    )
    return signal.reindex(index=genes, columns=kept).fillna(0)


def pearson_table(spectra, signal):
    """Pearson r of every motif column vs every program across genes; BH over all motif x program tests.

    One FDR family for the whole grid, because programs and motifs are selected from it ; the same
    family definition as the step 02 tests.

    spectra: programs x genes; signal: genes x motifs, same genes.
    """
    S = spectra.T.loc[signal.index].to_numpy()
    assert np.isfinite(S).all(), "Non-finite loadings"
    S = (S - S.mean(0)) / S.std(0)
    M = signal.to_numpy()
    M = (M - M.mean(0)) / M.std(0)
    n = len(signal)
    R = M.T @ S / n  # motifs x programs
    P = 2 * stats.t.sf(np.abs(R * np.sqrt((n - 2) / (1 - R**2))), n - 2)
    rows = []
    for j, program in enumerate(spectra.index.astype(int)):
        rank = (-R[:, j]).argsort().argsort() + 1
        rows.append(
            pd.DataFrame(
                {
                    "element_type": "enhancer",
                    "version": "v2",
                    "program": program,
                    "motif": signal.columns,
                    "pearson_r": R[:, j],
                    "pval": P[:, j],
                    "rank_by_r": rank,
                    "n_motifs": signal.shape[1],
                    "n_genes": n,
                }
            )
        )
    table = pd.concat(rows, ignore_index=True)
    table.insert(
        table.columns.get_loc("pval") + 1,
        "fdr",
        multipletests(table["pval"], method="fdr_bh")[1],
    )
    return table
