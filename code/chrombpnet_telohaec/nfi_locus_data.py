"""Data preparation for the motif locus figures (plotted by nfi_locus_figure.py); NFI by default.

The motif is chosen by motif_family (its display name, and the family used to select hits by default) or by an
explicit list of FiNeMo labels (motif_labels, e.g. ["FOX_0"] for FOXJ2). File names keep the "nfi_" prefix.

For one gene: scE2G links and FiNeMo hits in linked elements, the window (gene body, linked elements within
proximal_bp, and any linked element carrying an NFI hit), NFI sites (overlapping NFI calls merged; the strongest
call sets strand and CWM), transcripts and exons (canonical models plus non-canonical transcripts of the gene
with an exon over a site), ATAC peaks in the window (ChromBPNet / FiNeMo peak set, flagged when they overlap a
shown linked element), binned ATAC / contribution for the overview, and per-site zoom data (reference bases,
per-base contribution, CWM of the calling FiNeMo pattern aligned through FiNeMo's trim coordinates and oriented to
the strand of the site's strongest call), plus the trimmed compendium CWM of each calling pattern in its own (+)
orientation (pattern_cwm.tsv; drawn once per pattern in the figure).
Everything is written as TSV / JSON under <data_dir>/<gene>/ so plotting needs no genome-scale inputs.
"""

import gzip
import json
import os
import re

import numpy as np
import pandas as pd
import pyBigWig
import pysam

from finemo_cwm import FinemoCWMs
from locus_plots import bin_bigwig
from locus_tracks import (
    check_file,
    contribution_values,
    load_sce2g_links,
    open_tracks,
    positive_pattern_ids,
    query_finemo_hits,
)

FILES = {
    "meta": "meta.json",
    "links": "links.tsv",
    "hits": "finemo_hits.tsv",
    "nfi_calls": "nfi_calls.tsv",
    "sites": "nfi_sites.tsv",
    "transcripts": "transcripts.tsv",
    "exons": "exons.tsv",
    "atac": "overview_atac.tsv",
    "contrib": "overview_contribution.tsv",
    "zoom_bases": "zoom_bases.tsv",
    "zoom_cwm": "zoom_cwm.tsv",
    "pattern_cwm": "pattern_cwm.tsv",
    "peaks": "peaks.tsv",
}


def load_gene_and_neighbours(
    gtf_gz, gene, gene_id, pad_bp, gene_types=("protein_coding",)
):
    """Transcripts and exons from a GENCODE GTF.gz: all transcripts of `gene` with Ensembl gene ID `gene_id`
    (no version), plus canonical transcripts of other genes within pad_bp of it. Genes that only share the
    name (e.g. an lncRNA called RGS5) count as other genes. Returns (transcripts, exons) with 0-based starts."""
    rows = {"transcript": [], "exon": []}
    gene_rows = []
    with gzip.open(gtf_gz, "rt") as f:
        lines = [
            line.split("\t")
            for line in f
            if f'gene_name "{gene}";' in line or "Ensembl_canonical" in line
        ]
    for x in lines:
        if x[2] == "transcript" and f'gene_id "{gene_id}.' in x[8]:
            gene_rows.append((x[0], int(x[3]) - 1, int(x[4])))
    assert gene_rows, f"{gene} not found in {gtf_gz}"
    chrom = gene_rows[0][0]
    lo, hi = (
        min(r[1] for r in gene_rows) - pad_bp,
        max(r[2] for r in gene_rows) + pad_bp,
    )
    for x in lines:
        if x[0] != chrom or x[2] not in rows:
            continue
        s, e = int(x[3]) - 1, int(x[4])
        name = re.search(r'gene_name "([^"]+)"', x[8]).group(1)
        is_target = f'gene_id "{gene_id}.' in x[8]
        canonical = 'tag "Ensembl_canonical"' in x[8]
        gene_type = re.search(r'gene_type "([^"]+)"', x[8]).group(1)
        if not is_target and (
            not canonical or e < lo or s > hi or gene_type not in gene_types
        ):
            continue
        rows[x[2]].append(
            {
                "chrom": chrom,
                "start": s,
                "end": e,
                "strand": x[6],
                "gene": name if is_target or name != gene else f"{name} ({gene_type})",
                "transcript_id": re.search(r'transcript_id "([^".]+)', x[8]).group(1),
                "canonical": canonical,
            }
        )
    return pd.DataFrame(rows["transcript"]), pd.DataFrame(rows["exon"])


def merge_sites(hits):
    """Merge overlapping hits into sites; returns one row per site with the strongest call's details."""
    hits = hits.sort_values("start").reset_index(drop=True)
    site_ids, current_end, site = [], -1, 0
    for r in hits.itertuples():
        if r.start >= current_end:
            site += 1
            current_end = r.end
        else:
            current_end = max(current_end, r.end)
        site_ids.append(site)
    hits["site"] = site_ids
    best = hits.loc[hits.groupby("site")["hit_importance"].idxmax()].set_index("site")
    span = hits.groupby("site").agg(
        site_start=("start", "min"), site_end=("end", "max"), n_calls=("start", "size")
    )
    return span.join(best).reset_index(), hits


def prepare_nfi_locus(
    gene,
    paths,
    data_dir,
    proximal_bp=25_000,
    locus_pad_bp=3_000,
    motif_family="NFI",
    motif_labels=None,
    site_pad_bp=4,
    n_bins_overview=800,
    cwm_strand="hit",
):
    """Compute and save all data for one gene's motif locus figure; returns the site table.

    motif_labels=None selects hits by motif_family (NFI); a list selects exactly those FiNeMo labels.
    """
    assert cwm_strand in ("hit", "+"), (
        f"cwm_strand must be 'hit' or '+', got {cwm_strand!r}"
    )
    for key in [
        "sce2g",
        "pattern_names",
        "atac",
        "gtf",
        "fasta",
        "finemo",
        "contrib",
        "modisco_h5",
        "finemo_motif_data",
        "peaks",
    ]:
        check_file(paths[key])
    out = os.path.join(data_dir, gene)
    os.makedirs(out, exist_ok=True)

    # Links, hits and the window
    links_all = load_sce2g_links(paths["sce2g"], genes=[gene])
    assert len(links_all), f"No scE2G links for {gene}"
    chrom = links_all["ElementChr"].iloc[0]
    assert (links_all["ElementChr"] == chrom).all()
    gene_tss = int(links_all["GeneTSS"].iloc[0])
    finemo, contrib = open_tracks(paths["finemo"], paths["contrib"])
    keep = positive_pattern_ids(paths["pattern_names"])  # positive-pattern hits only
    hit_tables = []
    for r in links_all.itertuples():
        h = query_finemo_hits(
            finemo, chrom, int(r.ElementStart), int(r.ElementEnd), keep_patterns=keep
        )
        hit_tables.append(
            h.assign(
                element=r.ElementName,
                element_class=r.ElementClass,
                is_self_promoter=bool(r.isSelfPromoter),
                sce2g_score=r.Score,
            )
        )
    hits_all = pd.concat(hit_tables, ignore_index=True)

    def is_motif(h):
        if motif_labels is None:
            return h["motif_family"] == motif_family
        return h["motif_label"].isin(motif_labels)

    nfi_elements = set(hits_all.loc[is_motif(hits_all), "element"])

    gene_id = links_all["GeneEnsemblID"].iloc[0]
    transcripts, exons = load_gene_and_neighbours(
        paths["gtf"], gene, gene_id, pad_bp=10_000_000
    )
    canonical = transcripts[(transcripts["gene"] == gene) & transcripts["canonical"]]
    assert len(canonical) == 1, (
        f"Expected one canonical {gene} transcript, found {len(canonical)}"
    )
    body_start, body_end = (
        int(canonical["start"].iloc[0]),
        int(canonical["end"].iloc[0]),
    )
    near_body = (links_all["element_mid"] >= body_start - proximal_bp) & (
        links_all["element_mid"] <= body_end + proximal_bp
    )
    links_all["shown"] = near_body | links_all["ElementName"].isin(nfi_elements)
    links_all["has_nfi"] = links_all["ElementName"].isin(nfi_elements)
    links = links_all[links_all["shown"]].copy()
    locus_start = (
        int(min(links["ElementStart"].min(), body_start, gene_tss)) - locus_pad_bp
    )
    locus_end = int(max(links["ElementEnd"].max(), body_end, gene_tss)) + locus_pad_bp
    hits = hits_all[hits_all["element"].isin(links["ElementName"])].copy()
    print(
        f"{gene} {chrom}:{locus_start}-{locus_end} ({(locus_end - locus_start) / 1000:.0f} kb), "
        f"{len(links)} of {len(links_all)} linked elements shown, {len(nfi_elements)} with {motif_family} hits"
    )

    # NFI sites, CWMs of the calling pattern and zoom windows
    nfi_hits = hits[is_motif(hits)]
    assert len(nfi_hits), f"No {motif_family} hits in elements linked to {gene}"
    sites, nfi_calls = merge_sites(nfi_hits)
    fasta = pysam.FastaFile(paths["fasta"])
    cwms = FinemoCWMs(paths["modisco_h5"], paths["finemo_motif_data"])
    zooms = []
    for s in sites.itertuples():
        z_start, z_end = s.site_start - site_pad_bp, s.site_end + site_pad_bp
        # strongest call of the site; "hit" (default) orients the CWM to the hit strand (reverse complement for
        # '-' hits) so it matches the reference sequence; "+" keeps the pattern's own orientation for every site
        orientation = s.strand if cwm_strand == "hit" else cwm_strand
        cwm = cwms.cwm_at_hit(s.motif_id, orientation, s.start, s.end)
        zooms.append(
            {
                "site": s.site,
                "zoom_start": z_start,
                "zoom_end": z_end,
                "seq": fasta.fetch(chrom, z_start, z_end).upper(),
                "contrib": contribution_values(contrib, chrom, z_start, z_end),
                "cwm": cwm.loc[(cwm.index >= z_start) & (cwm.index < z_end)],
                "cwm_pattern": s.motif_id,
                "site_sequence": fasta.fetch(chrom, s.start, s.end).upper(),
            }
        )
    zoom_table = pd.DataFrame(
        [
            {k: v for k, v in z.items() if k not in ("seq", "contrib", "cwm")}
            for z in zooms
        ]
    )
    sites = sites.merge(zoom_table, on="site")
    overlapping = []
    for s in (
        sites.itertuples()
    ):  # transcripts of the gene with an exon over the site (e.g. alternative exons)
        e = exons[
            (exons["gene"] == gene)
            & (exons["start"] < s.site_end)
            & (exons["end"] > s.site_start)
        ]
        overlapping.append(";".join(sorted(set(e["transcript_id"]))))
    sites["exon_overlap_transcripts"] = overlapping
    extra = {t for v in overlapping for t in v.split(";") if t} - set(
        canonical["transcript_id"]
    )
    shown_tx = transcripts[
        (transcripts["canonical"] | transcripts["transcript_id"].isin(extra))
        & (transcripts["end"] > locus_start)
        & (transcripts["start"] < locus_end)
    ]
    shown_ex = exons[exons["transcript_id"].isin(shown_tx["transcript_id"])]

    # ATAC peaks in the window; linked = overlaps a shown scE2G-linked element
    peaks = pd.read_csv(
        paths["peaks"],
        sep="\t",
        header=None,
        usecols=[0, 1, 2],
        names=["chrom", "start", "end"],
    )
    peaks = peaks[
        (peaks["chrom"] == chrom)
        & (peaks["end"] > locus_start)
        & (peaks["start"] < locus_end)
    ].reset_index(drop=True)
    peaks["linked"] = [
        bool(((links["ElementStart"] < e) & (links["ElementEnd"] > s)).any())
        for s, e in zip(peaks["start"], peaks["end"])
    ]
    print(
        f"{gene}: {len(peaks)} ATAC peaks in the window, {int(peaks['linked'].sum())} overlap a linked element"
    )

    # Overview tracks
    atac = pyBigWig.open(paths["atac"])
    overview_atac = bin_bigwig(
        atac, chrom, locus_start, locus_end, n_bins_overview, "mean"
    )
    overview_contrib = bin_bigwig(
        contrib, chrom, locus_start, locus_end, n_bins_overview, "max"
    )
    overview_contrib["value"] = overview_contrib["value"].clip(lower=0)

    # Save
    sites.insert(0, "gene", gene)
    zoom_bases = pd.concat(
        [
            pd.DataFrame(
                {
                    "site": z["site"],
                    "position": np.arange(z["zoom_start"], z["zoom_end"]),
                    "base": list(z["seq"]),
                    "contribution": z["contrib"],
                }
            )
            for z in zooms
        ],
        ignore_index=True,
    )
    zoom_cwm = pd.concat(
        [
            z["cwm"].rename_axis("position").reset_index().assign(site=z["site"])
            for z in zooms
        ],
        ignore_index=True,
    )
    # compendium CWM of each calling pattern, once, in its own (+) orientation
    pattern_cwm = pd.concat(
        [
            cwms.trimmed_cwm(m, "+")
            .rename_axis("position")
            .reset_index()
            .assign(pattern=m)
            for m in sorted(sites["motif_id"].unique())
        ],
        ignore_index=True,
    )
    meta = {
        "gene": gene,
        "chrom": chrom,
        "gene_tss": gene_tss,
        "locus_start": locus_start,
        "locus_end": locus_end,
        "n_links_total": len(links_all),
        "n_links_shown": len(links),
        "motif_family": motif_family,
        **({"motif_labels": list(motif_labels)} if motif_labels is not None else {}),
        "proximal_bp": proximal_bp,
        "cwm_strand": cwm_strand,
        "site_pad_bp": site_pad_bp,
        # file names only: the data are committed, so no machine-specific paths
        "inputs": {k: os.path.basename(v) for k, v in paths.items()},
    }
    with open(os.path.join(out, FILES["meta"]), "w") as f:
        json.dump(meta, f, indent=1)
    tables = {
        "links": links_all,
        "hits": hits,
        "nfi_calls": nfi_calls,
        "sites": sites,
        "transcripts": shown_tx,
        "exons": shown_ex,
        "atac": overview_atac,
        "contrib": overview_contrib,
        "zoom_bases": zoom_bases,
        "zoom_cwm": zoom_cwm,
        "pattern_cwm": pattern_cwm,
        "peaks": peaks,
    }
    for key, table in tables.items():
        table.to_csv(os.path.join(out, FILES[key]), sep="\t", index=False)
    return sites


def load_nfi_locus(data_dir, gene):
    """Read the files written by prepare_nfi_locus for one gene."""
    out = os.path.join(data_dir, gene)
    with open(check_file(os.path.join(out, FILES["meta"]))) as f:
        data = {"meta": json.load(f)}
    for key, name in FILES.items():
        if key != "meta":
            data[key] = pd.read_csv(check_file(os.path.join(out, name)), sep="\t")
    return data
