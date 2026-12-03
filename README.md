# PerturbNMF-paper

Analysis code and figure sources for the **PerturbNMF** manuscript.

This repository contains only the analyses used in the paper. Exploratory and
superseded work lives in the private
[PerturbNMF-paper-internal](https://github.com/EngreitzLab/PerturbNMF-paper-internal)
repository.

Pipeline: <https://github.com/EngreitzLab/PerturbNMF>

## Layout

```
analysis/   one folder per paper analysis (src/ + figures/)
code/       shared helpers and path resolution
config/     external paths and shared parameters
data/       README documenting where input data lives (no raw data in git)
docs/       methods notes and decisions
```

## Environment

```bash
pixi install
```
