"""Motif sites in the scE2G-linked elements of a program's top genes.

Used by p38_nfi_motif_tests step 03 (all drawn hypotheses). For the top n_top genes by program loading, FiNeMo hits of the
chosen motif labels fully inside each gene's igvf10 TeloHAEC-CRISPRi scE2G-linked elements are collected. Element
type comes from scE2G isSelfPromoter (promoter = the gene's own promoter element, enhancer = every other linked
element). Sites = distinct sites (overlapping calls of several patterns or both strands counted once), in total
and per element type. Column names carry the program number and a short motif tag (e.g. p34_rank, n_nfi_sites).
"""

import numpy as np
import pandas as pd

from locus_tracks import (
    count_sites,
    load_sce2g_links,
    open_tracks,
    positive_pattern_ids,
    query_finemo_hits,
)


def program_ranks(spectra, program):
    """Loadings of one program sorted high to low (stable sort, as in the PerturbNMF plotting scripts) and 1-based ranks."""
    loading = spectra.loc[program].sort_values(ascending=False, kind="stable")
    rank = pd.Series(np.arange(1, len(loading) + 1), index=loading.index)
    return loading, rank


def top_gene_motif_sites(spectra, program, motif_labels, tag, paths, n_top=300):
    """Per-gene site counts for the top n_top genes of a program; returns (gene table, motif calls)."""
    loading, rank = program_ranks(spectra, program)
    top = loading.index[:n_top]
    links = load_sce2g_links(paths["sce2g"], genes=list(top))
    finemo, _ = open_tracks(paths["finemo"], paths["contrib"])
    keep = positive_pattern_ids(paths["pattern_names"])
    tables = []
    for r in links.itertuples():
        h = query_finemo_hits(
            finemo,
            r.ElementChr,
            int(r.ElementStart),
            int(r.ElementEnd),
            keep_patterns=keep,
        )
        tables.append(
            h[h["motif_label"].isin(motif_labels)].assign(
                gene=r.GeneSymbol,
                element=r.ElementName,
                is_self_promoter=r.isSelfPromoter,
            )
        )
    calls = pd.concat(tables, ignore_index=True).drop_duplicates(
        ["gene", "chrom", "start", "end", "strand", "motif_id"]
    )
    assert len(calls), (
        f"No {motif_labels} hits in the linked elements of the top P{program} genes"
    )

    genes = pd.DataFrame(
        {
            "gene": top,
            f"p{program}_rank": rank[top].to_numpy(),
            f"p{program}_loading": loading[top].to_numpy(),
        }
    )
    genes["has_linked_enhancer"] = genes["gene"].isin(links["GeneSymbol"])
    by_gene = calls.groupby("gene")
    genes[f"n_{tag}_calls"] = genes["gene"].map(by_gene.size()).fillna(0).astype(int)
    genes[f"n_{tag}_sites"] = (
        genes["gene"]
        .map(by_gene[["start", "end"]].apply(count_sites))
        .fillna(0)
        .astype(int)
    )
    is_promoter = calls["is_self_promoter"].astype(bool)
    for label, subset in [
        ("enhancer", calls[~is_promoter]),
        ("promoter", calls[is_promoter]),
    ]:
        genes[f"n_{label}_{tag}_sites"] = (
            genes["gene"]
            .map(subset.groupby("gene")[["start", "end"]].apply(count_sites))
            .fillna(0)
            .astype(int)
        )
    genes[f"n_enhancers_with_{tag}"] = (
        genes["gene"]
        .map(calls[~is_promoter].groupby("gene")["element"].nunique())
        .fillna(0)
        .astype(int)
    )
    genes[f"{tag}_labels"] = (
        genes["gene"]
        .map(by_gene["motif_label"].apply(lambda s: ";".join(sorted(set(s)))))
        .fillna("")
    )
    return genes, calls


def top_genes_table(genes, program, tag, n_shown):
    """The n_shown top genes by loading, flagged by an enhancer site (has_enhancer_<tag>)."""
    genes = genes.copy()
    genes[f"has_enhancer_{tag}"] = genes[f"n_enhancers_with_{tag}"] > 0
    top = genes.sort_values(f"p{program}_rank").head(n_shown).reset_index(drop=True)
    assert (top[f"p{program}_rank"] == np.arange(1, n_shown + 1)).all(), (
        "Top genes are not ranks 1 to n_shown"
    )
    return genes, top
