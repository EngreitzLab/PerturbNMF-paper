"""Gene-level enhancer motif data and the program x motif tests of p38_nfi_motif_tests step 02.

Enhancers = scE2G-linked elements with isSelfPromoter False, one row per (element, gene). A hit belongs to an
enhancer when it lies fully inside it.
- tf_motif_map: perturbed-TF -> FiNeMo label map through the MotifCompendium database TFs of each pattern.
- gene_enhancer_table: per gene, number and total size of linked enhancers, control-cell expression and enhancer
  hit counts per motif label (the adjusted presence model's inputs).
- logit_or: odds ratio of a 0/1 group on motif presence, adjusted for covariates.
- load_scored_hits / score_tables / carrier_tests: the carrier-conditional Fi-NeMo score test.
"""

import subprocess

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.tools.sm_exceptions import PerfectSeparationError

from locus_tracks import (
    check_file,
    hits_in_elements,
    load_finemo_bed,
    positive_pattern_ids,
)
from program_motif_genes import program_ranks

COVARIATES = ["log1p_n_enhancers", "log1p_enhancer_kb", "log10_cp10k"]


def tf_motif_map(bed_file, pattern_file, motifs):
    """(tf, motif, motif_hits_genomewide) for every MotifCompendium database TF of a pattern with a tested label.

    The BED name field is label|pattern|...; the pattern table maps pattern_id to database_tfs. Hits of negative
    patterns are not counted.
    """
    out = subprocess.run(
        f"zcat {check_file(bed_file)} | cut -f4 | cut -d'|' -f1,2 | sort | uniq -c",
        shell=True,
        capture_output=True,
        text=True,
        check=True,
    ).stdout.split("\n")
    bed = pd.DataFrame(
        [line.split() for line in out if line.strip()], columns=["n_hits", "lp"]
    )
    bed["n_hits"] = bed["n_hits"].astype(int)
    bed[["motif", "pattern"]] = bed["lp"].str.split("|", expand=True)
    patterns = pd.read_csv(check_file(pattern_file), sep="\t")
    # positive patterns only: NFY-PBX_0 is also the label of a negative pattern
    bed = bed[bed["pattern"].isin(positive_pattern_ids(pattern_file))]
    mapped = bed.merge(patterns, left_on="pattern", right_on="pattern_id")
    mapped = mapped[mapped["motif"].isin(motifs)]
    tf_motif = (
        mapped.assign(tf=mapped["database_tfs"].fillna("").str.split(","))
        .explode("tf")
        .query("tf != ''")[["tf", "motif"]]
        .drop_duplicates()
        .reset_index(drop=True)
    )
    tf_motif["motif_hits_genomewide"] = tf_motif["motif"].map(
        bed.groupby("motif")["n_hits"].sum()
    )
    return tf_motif


def linked_enhancers(links, genes):
    """Linked enhancers of the given genes, one row per (element, gene)."""
    enh = links[~links["isSelfPromoter"].astype(bool)].drop_duplicates(
        ["GeneSymbol", "ElementName"]
    )
    return enh[enh["GeneSymbol"].isin(genes)]


def gene_enhancer_table(links, enhancer_counts, genes, expression_file):
    """Genes with >= 1 linked enhancer: covariates, log1p total enhancer hits (all labels) and per-label counts.

    enhancer_counts: gene x label enhancer hit counts, gene_motif_counts(links, bed)["enhancer"].
    """
    enh = linked_enhancers(links, genes)
    table = pd.DataFrame(index=sorted(set(enh["GeneSymbol"])))
    table.index.name = "gene"
    table["n_linked_enhancers"] = enh.groupby("GeneSymbol").size()
    table["linked_enhancer_kb"] = (enh["ElementEnd"] - enh["ElementStart"]).groupby(
        enh["GeneSymbol"]
    ).sum() / 1e3
    table["log1p_n_enhancers"] = np.log1p(table["n_linked_enhancers"])
    table["log1p_enhancer_kb"] = np.log1p(table["linked_enhancer_kb"])
    expression = pd.read_csv(check_file(expression_file), sep="\t").set_index("gene")
    table["log10_cp10k"] = np.log10(
        expression["ctrl_mean_cp10k"].reindex(table.index) + 0.01
    )
    assert table.notna().all().all(), "Missing covariates"
    counts = enhancer_counts.reindex(table.index).fillna(0)
    table["log1p_total_hits"] = np.log1p(counts.sum(axis=1))
    return table, counts.astype(int)


def logit_or(y, group, covariates):
    """Odds ratio of group (0/1) on y adjusted for covariates: (OR, CI low, CI high, p); NaNs if not fitted.

    Fits that fail (perfect separation, singular design) or do not converge return NaNs.
    """
    X = sm.add_constant(pd.concat([group.rename("group"), covariates], axis=1))
    try:
        fit = sm.Logit(y, X).fit(disp=0, maxiter=200)
    except (np.linalg.LinAlgError, PerfectSeparationError, ValueError):
        return (np.nan,) * 4
    if not fit.mle_retvals["converged"]:
        return (np.nan,) * 4
    low, high = fit.conf_int().loc["group"]
    return (
        float(np.exp(fit.params["group"])),
        float(np.exp(low)),
        float(np.exp(high)),
        float(fit.pvalues["group"]),
    )


def fdr_where_tested(p):
    """BH FDR over the non-missing p-values; NaN elsewhere."""
    out = pd.Series(np.nan, index=p.index)
    ok = p.notna()
    if ok.any():
        out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out


def load_scored_hits(raw_file, bed_file, motifs, score_cols):
    """Exported QC-passing pos-pattern hits of the tested motifs with Fi-NeMo's scores.

    raw_file = Fi-NeMo hits_unique.tsv (scores); the IGV BED is the QC'd export (cwm_similarity >= 0.8, overlaps
    collapsed) and gives the labels. Joined on chrom, start, end, strand and pattern.
    """
    raw = pd.read_csv(
        check_file(raw_file),
        sep="\t",
        usecols=["chr", "start", "end", "strand", "motif_name"] + score_cols,
    ).rename(columns={"chr": "chrom"})
    raw = raw[raw["motif_name"].str.startswith("pos_patterns.")].copy()
    raw["motif_id"] = "cluster_" + raw["motif_name"].str.split(".").str[1]
    # the raw table is already restricted to pos_patterns, so keep the same patterns in the BED
    bed = load_finemo_bed(bed_file, keep_patterns=set(raw["motif_id"]))
    key = ["chrom", "start", "end", "strand", "motif_id"]
    hits = bed[key + ["motif_label"]].merge(
        raw.drop(columns=["motif_name"]), on=key, how="inner"
    )
    n_bed_pos = len(bed.merge(raw[key].drop_duplicates(), on=key))
    assert len(hits) == n_bed_pos, "Duplicate raw hits for a BED hit"
    print(f"QC BED pos-pattern hits {len(bed):,}; with Fi-NeMo scores {n_bed_pos:,}")
    return hits[hits["motif_label"].isin(motifs)].reset_index(drop=True)


def score_tables(hits, links, genes, score_cols):
    """Gene x motif score tables: sum over hits fully inside linked enhancers of score x scE2G Score."""
    enh = linked_enhancers(links, genes)
    elements = (
        enh[["ElementChr", "ElementStart", "ElementEnd", "ElementName"]]
        .drop_duplicates("ElementName")
        .rename(
            columns={
                "ElementChr": "chrom",
                "ElementStart": "start",
                "ElementEnd": "end",
            }
        )
        .reset_index(drop=True)
    )
    pairs = hits_in_elements(hits, elements[["chrom", "start", "end"]])
    eh = pairs.assign(
        ElementName=elements.loc[pairs["element_index"], "ElementName"].to_numpy(),
        motif=hits.loc[pairs["hit_index"], "motif_label"].to_numpy(),
        **{c: hits.loc[pairs["hit_index"], c].to_numpy() for c in score_cols},
    )
    gh = eh.merge(enh[["ElementName", "GeneSymbol", "Score"]], on="ElementName")
    return {
        c: (gh[c] * gh["Score"])
        .groupby([gh["GeneSymbol"], gh["motif"]])
        .sum()
        .unstack(fill_value=0)
        for c in score_cols
    }


def carrier_tests(scores, spectra, motifs, min_carriers, n_top, technical):
    """One-sided Mann-Whitney U per program x motif among carriers (score > 0); one row per test run.

    Foreground = carriers among the program's top n_top genes, background = all other carriers; tests run only
    with >= min_carriers in each group. AUC = U / (n_fg n_bg). BH over all tests. motif_rank = AUC rank within the
    program; program_rank = AUC rank among the non-technical programs tested for the motif.
    """
    rows = []
    for p in spectra.index:
        top = set(program_ranks(spectra, p)[0].index[:n_top])
        is_top = scores.index.isin(top)
        for m in motifs:
            s = scores[m] if m in scores else pd.Series(0.0, index=scores.index)
            carrier = s > 0
            fg, bg = s[carrier & is_top], s[carrier & ~is_top]
            if len(fg) < min_carriers or len(bg) < min_carriers:
                continue
            u, pval = stats.mannwhitneyu(fg, bg, alternative="greater")
            rows.append(
                {
                    "program": p,
                    "motif": m,
                    "n_carriers_top": len(fg),
                    "n_carriers_other": len(bg),
                    "auc": u / (len(fg) * len(bg)),
                    "median_ratio": fg.median() / bg.median(),
                    "p": pval,
                }
            )
    t = pd.DataFrame(rows)
    t["fdr"] = multipletests(t["p"], method="fdr_bh")[1]
    t["motif_rank"] = t.groupby("program")["auc"].rank(ascending=False, method="min")
    t["n_motifs_tested"] = t.groupby("program")["auc"].transform("size")
    nt = t[~t["program"].isin(technical)].copy()
    nt["program_rank"] = nt.groupby("motif")["auc"].rank(ascending=False, method="min")
    nt["n_programs_tested"] = nt.groupby("motif")["auc"].transform("size")
    return t.merge(
        nt[["program", "motif", "program_rank", "n_programs_tested"]],
        on=["program", "motif"],
        how="left",
    )
