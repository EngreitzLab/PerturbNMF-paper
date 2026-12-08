"""Gene x motif FiNeMo hit counts in scE2G-linked elements, per element type from isSelfPromoter.

promoter = links with isSelfPromoter True (the gene's own promoter element), enhancer = all other linked elements.
Per gene x motif label, FiNeMo hits fully inside the gene's linked elements of that type are counted and summed over
elements (an element linked to several genes counts for each). The enhancer counts feed the presence test and
covariates of step 02 (motif_tests.py).
"""

import numpy as np

from locus_tracks import hits_in_elements


def gene_motif_counts(links, hits):
    """Gene x motif-label hit counts per element type ('enhancer', 'promoter' from isSelfPromoter)."""
    assert links["isSelfPromoter"].dtype == bool, "isSelfPromoter must be boolean"
    elements = (
        links[["ElementChr", "ElementStart", "ElementEnd"]]
        .drop_duplicates()
        .reset_index(drop=True)
    )
    elements.columns = ["chrom", "start", "end"]
    pairs = hits_in_elements(hits, elements)
    pairs["motif_label"] = hits.loc[pairs["hit_index"], "motif_label"].to_numpy()
    per_element = (
        pairs.groupby(["element_index", "motif_label"]).size().rename("n").reset_index()
    )
    key = elements.reset_index().rename(columns={"index": "element_index"})
    linked = links.merge(
        key,
        left_on=["ElementChr", "ElementStart", "ElementEnd"],
        right_on=["chrom", "start", "end"],
    )
    linked["element_type"] = np.where(linked["isSelfPromoter"], "promoter", "enhancer")
    counts = linked[["GeneSymbol", "element_type", "element_index"]].merge(
        per_element, on="element_index"
    )
    return {
        et: c.groupby(["GeneSymbol", "motif_label"])["n"].sum().unstack(fill_value=0)
        for et, c in counts.groupby("element_type")
    }
