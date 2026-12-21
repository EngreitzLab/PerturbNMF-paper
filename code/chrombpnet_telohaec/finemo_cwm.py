"""CWMs of the FiNeMo patterns, placed on genome coordinates of a hit.

FiNeMo hits span the trimmed CWM (motif_start..motif_end in its motif_data.tsv, per strand); the CWMs are the
contrib_scores of the compendium patterns in the MoDISco h5 FiNeMo was run with (pos_patterns.<cluster>).
A '-' strand hit uses the reverse-complemented CWM with the '-' strand trim coordinates.
"""

import h5py
import numpy as np
import pandas as pd

BASES = list("ACGT")


class FinemoCWMs:
    """Lookup of FiNeMo CWMs and trim offsets; cwm_at_hit() returns a positions x ACGT DataFrame."""

    def __init__(self, modisco_h5, motif_data_tsv):
        self.h5 = h5py.File(modisco_h5, "r")
        motif_data = pd.read_csv(motif_data_tsv, sep="\t")
        self.trim = motif_data.set_index(["motif_name", "strand"])[
            ["motif_start", "motif_end"]
        ]

    def cwm_at_hit(self, motif_id, strand, hit_start, hit_end):
        """CWM of a hit's pattern, oriented to the hit strand, indexed by genome position (0-based).

        motif_id is the FiNeMo export label "cluster_<n>" (pattern pos_patterns.<n>). The trimmed CWM length must
        equal the hit length, which checks that the hit and CWM line up.
        """
        assert motif_id.startswith("cluster_"), f"Unexpected motif id {motif_id}"
        number = motif_id.split("_", 1)[1]
        name = f"pos_patterns.{number}"
        cwm = np.asarray(
            self.h5["pos_patterns"][number]["contrib_scores"][:], dtype=float
        )
        assert cwm.shape[1] == 4, f"{name} CWM is not positions x 4"
        if strand == "-":
            cwm = cwm[::-1, ::-1]  # reverse complement (ACGT order is symmetric)
        start, end = self.trim.loc[(name, strand)]
        assert end - start == hit_end - hit_start, (
            f"{name} ({strand}) trimmed length {end - start} != hit length {hit_end - hit_start}"
        )
        index = np.arange(hit_start - start, hit_start - start + len(cwm))
        return pd.DataFrame(cwm, columns=BASES, index=index)

    def trimmed_cwm(self, motif_id, strand="+"):
        """Trimmed CWM of a pattern (the span FiNeMo hits cover), positions 0..L-1 x ACGT, in the given orientation."""
        assert motif_id.startswith("cluster_"), f"Unexpected motif id {motif_id}"
        number = motif_id.split("_", 1)[1]
        name = f"pos_patterns.{number}"
        cwm = np.asarray(
            self.h5["pos_patterns"][number]["contrib_scores"][:], dtype=float
        )
        if strand == "-":
            cwm = cwm[::-1, ::-1]
        start, end = self.trim.loc[(name, strand)]
        return pd.DataFrame(cwm[start:end], columns=BASES)
