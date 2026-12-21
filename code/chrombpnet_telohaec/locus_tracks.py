"""Helpers to read locus-level tracks: scE2G links, FiNeMo hits and ChromBPNet contribution.

Used by the gene-selection and locus-plot scripts so both read the tracks the same way.
"""

import os
import re

import numpy as np
import pandas as pd
import pyBigWig
import pysam

ENHANCER_CLASSES = ("genic", "intergenic")
FINEMO_BED_COLUMNS = [
    "chrom",
    "start",
    "end",
    "name",
    "score",
    "strand",
    "thick_start",
    "thick_end",
    "rgb",
]


def check_file(path):
    """Fail fast with a clear message when an input file is missing."""
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Input file not found: {path}")
    return path


def motif_family(label):
    """Collapse a FiNeMo motif label to its family by removing the trailing cluster index (NFI_1 -> NFI)."""
    return re.sub(r"_\d+$", "", label)


def load_sce2g_links(path, genes=None):
    """Read a scE2G e2g.tsv(.gz) table, optionally keeping only links to the given gene symbols.

    Adds element midpoint and signed distance to the target TSS (element midpoint minus TSS).
    """
    links = pd.read_csv(check_file(path), sep="\t", comment="#")
    required = {
        "ElementChr",
        "ElementStart",
        "ElementEnd",
        "ElementName",
        "ElementClass",
        "GeneSymbol",
        "GeneTSS",
        "Score",
    }
    missing = required - set(links.columns)
    if missing:
        raise ValueError(f"scE2G table {path} lacks columns: {sorted(missing)}")
    if genes is not None:
        links = links[links["GeneSymbol"].isin(genes)].copy()
    links["element_mid"] = (links["ElementStart"] + links["ElementEnd"]) // 2
    links["distance_to_tss"] = links["element_mid"] - links["GeneTSS"]
    return links


def positive_pattern_ids(pattern_file):
    """Pattern ids (cluster_<n>) of the positive TF-MoDISco patterns, from motif_pattern_tfs.tsv (posneg column).

    The FiNeMo BED holds hits of positive and negative patterns, and one label (NFY-PBX_0) is carried by both, so
    filtering by label is not enough; the analyses use positive-pattern hits only.
    """
    patterns = pd.read_csv(
        check_file(pattern_file), sep="\t", usecols=["pattern_id", "posneg"]
    )
    assert set(patterns["posneg"]) <= {"pos", "neg"}, "posneg must be pos or neg"
    assert patterns["pattern_id"].is_unique, "Duplicate pattern ids"
    return set(patterns.loc[patterns["posneg"] == "pos", "pattern_id"])


def query_finemo_hits(tabix_file, chrom, start, end, *, keep_patterns):
    """Return FiNeMo hits fully inside [start, end) from a bgzipped, tabix-indexed BED9, restricted to the
    pattern ids in keep_patterns (positive_pattern_ids()).

    The BED name field is "motif_label|motif_id|sim=<x>" and the score is hit_importance x 1000 (capped at
    1000), as written by build_finemo_bed_colored_by_motif.py.
    """
    rows = [line.split("\t") for line in tabix_file.fetch(chrom, start, end)]
    hits = pd.DataFrame(rows, columns=FINEMO_BED_COLUMNS)
    hits = hits.drop(columns=["thick_start", "thick_end", "rgb"])
    empty = (
        hits.drop(columns=["name", "score"])
        .iloc[:0]
        .assign(
            motif_label=[],
            motif_id=[],
            hit_similarity=[],
            hit_importance=[],
            motif_family=[],
        )
    )
    if hits.empty:
        return empty
    hits[["start", "end", "score"]] = hits[["start", "end", "score"]].astype(int)
    hits = hits[(hits["start"] >= start) & (hits["end"] <= end)].copy()
    if hits.empty:  # hits overlap the region but none lies fully inside
        return empty
    parts = hits["name"].str.split("|", expand=True)
    hits["motif_label"] = parts[0]
    hits["motif_id"] = parts[1]
    hits["hit_similarity"] = parts[2].str.replace("sim=", "", regex=False).astype(float)
    hits["hit_importance"] = hits["score"] / 1000
    hits["motif_family"] = hits["motif_label"].map(motif_family)
    hits = hits[hits["motif_id"].isin(keep_patterns)]
    if hits.empty:
        return empty
    return hits.drop(columns=["name", "score"])


def contribution_values(bigwig, chrom, start, end):
    """Per-base ChromBPNet contribution over [start, end); bases without a value are returned as 0."""
    vals = np.asarray(bigwig.values(chrom, start, end, numpy=True), dtype=float)
    return np.nan_to_num(vals, nan=0.0)


def open_tracks(finemo_bed_gz, contrib_bw):
    """Open the FiNeMo tabix file and the contribution bigWig after checking that they exist."""
    check_file(finemo_bed_gz)
    check_file(finemo_bed_gz + ".tbi")
    return pysam.TabixFile(finemo_bed_gz), pyBigWig.open(check_file(contrib_bw))


def count_sites(hits):
    """Number of distinct sites among hits: overlapping hits (same site called by two patterns or on both
    strands) count once. hits needs start and end columns."""
    if len(hits) == 0:
        return 0
    n, current_end = 0, -1
    for r in hits.sort_values("start").itertuples():
        if r.start >= current_end:
            n += 1
            current_end = r.end
        else:
            current_end = max(current_end, r.end)
    return n


def load_finemo_bed(path, *, keep_patterns):
    """Read the whole FiNeMo BED9 (as written by build_finemo_bed_colored_by_motif.py) into a DataFrame with
    the same parsed columns as query_finemo_hits, restricted to the pattern ids in keep_patterns
    (positive_pattern_ids())."""
    hits = pd.read_csv(
        check_file(path),
        sep="\t",
        header=None,
        names=FINEMO_BED_COLUMNS,
        compression="gzip",
    )
    parts = hits["name"].str.split("|", expand=True)
    hits["motif_label"] = parts[0]
    hits["motif_id"] = parts[1]
    hits["hit_similarity"] = parts[2].str.replace("sim=", "", regex=False).astype(float)
    hits["hit_importance"] = hits["score"] / 1000
    hits["motif_family"] = hits["motif_label"].map(motif_family)
    n_all = len(hits)
    hits = hits[hits["motif_id"].isin(keep_patterns)].reset_index(drop=True)
    print(f"FiNeMo BED: {len(hits):,} of {n_all:,} hits from the kept patterns")
    return hits.drop(columns=["thick_start", "thick_end", "rgb", "name", "score"])


def hits_in_elements(hits, elements):
    """Pairs (element index, hit index) for hits fully inside each element [start, end), same rule as
    query_finemo_hits. elements needs chrom, start, end columns; both tables keep their own index."""
    pairs = []
    for chrom, el in elements.groupby("chrom"):
        h = hits[hits["chrom"] == chrom].sort_values("start")
        starts, ends, idx = (
            h["start"].to_numpy(),
            h["end"].to_numpy(),
            h.index.to_numpy(),
        )
        lo = np.searchsorted(starts, el["start"].to_numpy(), side="left")
        hi = np.searchsorted(starts, el["end"].to_numpy(), side="left")
        for e_idx, a, b, e_end in zip(el.index, lo, hi, el["end"].to_numpy()):
            inside = ends[a:b] <= e_end
            pairs.extend((e_idx, i) for i in idx[a:b][inside])
    return pd.DataFrame(pairs, columns=["element_index", "hit_index"])
