"""Input paths for the PerturbNMF paper analyses (values live in config/paths.yaml).

From figure/<name>/src/ or analysis/<name>/src/:

    from paths import RESULT_E8GPU, figures_dir

Check that every configured path exists:  python code/paths.py

Values in config/paths.local.yaml (gitignored), if present, override config/paths.yaml.
"""

import os

import yaml

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGURE_ROOT = os.path.join(REPO_ROOT, "figure")       # one folder per paper figure panel
ANALYSIS_ROOT = os.path.join(REPO_ROOT, "analysis")   # supporting analyses (not a figure panel)

with open(os.path.join(REPO_ROOT, "config", "paths.yaml")) as fh:
    _CFG = yaml.safe_load(fh)

# Machine-specific values (gitignored) override the shared file key by key; keys must already exist in
# paths.yaml so a typo cannot add an input silently. Template: config/paths.local.example.yaml
LOCAL_CONFIG = os.path.join(REPO_ROOT, "config", "paths.local.yaml")
if os.path.exists(LOCAL_CONFIG):
    with open(LOCAL_CONFIG) as fh:
        _local = yaml.safe_load(fh) or {}
    _unknown = sorted(set(_local) - set(_CFG))
    if _unknown:
        raise KeyError(f"{LOCAL_CONFIG}: keys not in config/paths.yaml: {_unknown}")
    _CFG.update(_local)

RESULT_E8GPU = _CFG["result_e8gpu"]
RESULT_SK_CPU_CONVERGE = _CFG["result_sk_cpu_converge"]
RESULT_2021CPU = _CFG["result_2021cpu"]
BENCHMARKING = _CFG["benchmarking"]
CORE_PLOTTING_SCRIPTS = _CFG["core_plotting_scripts"]
CHROMBPNET_TELOHAEC_ROOT = _CFG["chrombpnet_telohaec_root"]
SCE2G_LINKS = _CFG["sce2g_links_telohaec_crispri"]
SCE2G_ATAC = _CFG["sce2g_atac_telohaec_crispri"]
GENOME_FASTA = _CFG["genome_fasta_hg38"]
GENCODE_GTF = _CFG["gencode_gtf_hg38"]
NFIB_PSEUDOBULK_DE = _CFG["nfib_pseudobulk_de"]


def figures_dir(name, *subdirs, create=True):
    """Return <figure|analysis>/<name>/figures/<subdirs...>, creating it.

    Looks for <name> under figure/ first, then analysis/; a new name goes under figure/.
    """
    root = next((r for r in (FIGURE_ROOT, ANALYSIS_ROOT) if os.path.isdir(os.path.join(r, name))),
                FIGURE_ROOT)
    path = os.path.join(root, name, "figures", *subdirs)
    if create:
        os.makedirs(path, exist_ok=True)
    return path


if __name__ == "__main__":
    missing = [f"{k}: {v}" for k, v in _CFG.items() if not os.path.exists(v)]
    if missing:
        hint = "" if os.path.exists(LOCAL_CONFIG) else "\n(no config/paths.local.yaml; see config/paths.local.example.yaml)"
        raise SystemExit("MISSING:\n  " + "\n  ".join(missing) + hint)
    print(f"OK: all {len(_CFG)} configured paths exist.")
