"""Input paths for the PerturbNMF paper analyses (values live in config/paths.yaml).

From figure/<name>/src/ or analysis/<name>/src/:

    from paths import RESULT_E8GPU, figures_dir

Check that every configured path exists:  python code/paths.py
"""

import os

import yaml

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGURE_ROOT = os.path.join(REPO_ROOT, "figure")       # one folder per paper figure panel
ANALYSIS_ROOT = os.path.join(REPO_ROOT, "analysis")   # supporting analyses (not a figure panel)

with open(os.path.join(REPO_ROOT, "config", "paths.yaml")) as fh:
    _CFG = yaml.safe_load(fh)

RESULT_E8GPU = _CFG["result_e8gpu"]
RESULT_SK_CPU_CONVERGE = _CFG["result_sk_cpu_converge"]
RESULT_2021CPU = _CFG["result_2021cpu"]
BENCHMARKING = _CFG["benchmarking"]
CORE_PLOTTING_SCRIPTS = _CFG["core_plotting_scripts"]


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
        raise SystemExit("MISSING:\n  " + "\n  ".join(missing))
    print(f"OK: all {len(_CFG)} configured paths exist.")
