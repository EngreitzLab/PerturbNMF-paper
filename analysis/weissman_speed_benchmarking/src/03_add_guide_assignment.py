#!/usr/bin/env python3
"""Add the guide matrix and a constant condition column to the cNMF h5mu files, in place.

Why this is needed
------------------
The prepped input (00_prep_data.py) carries only per-cell labels: obs['sgID_AB'] (the A|B
dual-sgRNA construct, 11,187 of them) and obs['gene'] (its target, 9,867 incl.
'non-targeting'). Inference therefore wrote no uns guide_names / guide_targets and no
obsm guide_assignment, and Stage 2 compute_perturbation_association needs all three in the
cNMF modality.

The eval also runs the perturbation test once per level of rna.obs[categorical_key]. The only
existing column is gem_group (267 lanes), so a constant obs['type'] = 'K562' is added too.

What is written (new keys only; nothing existing is touched):
    mod/cNMF/uns/guide_names        sgID_AB categories
    mod/cNMF/uns/guide_targets      target gene per sgID, same order
    mod/cNMF/obsm/guide_assignment  CSR bool, cells x guides, one True per cell
    mod/{rna,cNMF}/obs/type         constant categorical 'K562' (+ column-order attr)

bool, not float: the eval densifies the matrix (.toarray()); 1.99M x 11,187 is ~22 GB as
bool, ~178 GB as float64.

Idempotent: a file that already has guide_assignment is skipped. Run with --dry-run first.
"""

import argparse
import sys

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.experimental import read_elem, write_elem

CONDITION_KEY = "type"
CONDITION = "K562"


def patch(path, dry_run):
    mode = "r" if dry_run else "r+"
    with h5py.File(path, mode) as f:
        if "guide_assignment" in f["mod/cNMF/obsm"]:
            print(f"  SKIP {path}: mod/cNMF/obsm/guide_assignment already present")
            return False

        bc_rna = f["mod/rna/obs/cell_barcode"][:]
        bc_prog = f["mod/cNMF/obs/cell_barcode"][:]
        if not np.array_equal(bc_rna, bc_prog):
            raise SystemExit(f"  ABORT {path}: rna/cNMF barcodes differ -- rows are not aligned")

        sg = read_elem(f["mod/rna/obs/sgID_AB"])
        gene = read_elem(f["mod/rna/obs/gene"])
        if sg.isna().any() or gene.isna().any():
            raise SystemExit(f"  ABORT {path}: cells without sgID_AB/gene")

        # target per construct, in sgID category order
        pairs = pd.DataFrame({"sg": sg, "gene": gene}).drop_duplicates()
        if pairs["sg"].duplicated().any():
            raise SystemExit(f"  ABORT {path}: an sgID_AB maps to more than one gene")
        guide_names = np.asarray(sg.categories, dtype=object)
        target_of = pairs.set_index("sg")["gene"].astype(str)
        guide_targets = target_of.reindex(guide_names).to_numpy(dtype=object)
        if pd.isna(guide_targets).any():
            raise SystemExit(f"  ABORT {path}: unused sgID_AB categories have no target")

        n = len(bc_rna)
        codes = sg.codes.astype(np.int64)
        assign = sp.csr_matrix(
            (np.ones(n, dtype=bool), (np.arange(n), codes)), shape=(n, len(guide_names))
        )

        n_ref = int((guide_targets == "non-targeting").sum())
        print(f"  {path}")
        print(f"    barcodes aligned : True ({n:,} cells)")
        print(f"    guide matrix     : {assign.shape}, nnz={assign.nnz:,}, dtype={assign.dtype}")
        print(f"    targets          : {len(set(guide_targets)):,} ({n_ref} non-targeting guides)")

        if dry_run:
            print(f"    would write      : uns guide_names/guide_targets, obsm guide_assignment, obs['{CONDITION_KEY}']")
            return False

        prog = f["mod/cNMF"]
        write_elem(prog["uns"], "guide_names", guide_names)
        write_elem(prog["uns"], "guide_targets", guide_targets)
        write_elem(prog["obsm"], "guide_assignment", assign)

        for mod in ("rna", "cNMF"):
            obs = f[f"mod/{mod}/obs"]
            if CONDITION_KEY in obs:
                raise SystemExit(f"  ABORT {path}: mod/{mod}/obs/{CONDITION_KEY} already exists")
            write_elem(obs, CONDITION_KEY, pd.Categorical([CONDITION] * n))
            order = list(obs.attrs["column-order"]) + [CONDITION_KEY]
            obs.attrs["column-order"] = np.array(order, dtype=object)
        print("    written")
        return True


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("h5mu", nargs="+", help="Paths to .h5mu files to patch in place")
    p.add_argument("--dry-run", action="store_true", help="Report what would change without writing")
    args = p.parse_args()

    print("DRY RUN -- no files will be modified\n" if args.dry_run else "PATCHING IN PLACE\n")
    n = sum(patch(path, args.dry_run) for path in args.h5mu)
    print(f"\n{n} file(s) modified")
    return 0


if __name__ == "__main__":
    sys.exit(main())
