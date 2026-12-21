# Kosmos hypothesis discovery and prioritization: prompts and instructions

Prompts and supporting instructions of the two-stage Kosmos (Edison Scientific) workflow that generated and
prioritized regulator–program hypotheses from the TeloHAEC CRISPRi Perturb-seq screen (Figure 2g; see Methods).

Prompts and instructions written by Philine Guckelberger.

## Contents

| Folder | Files | Used for |
|---|---|---|
| `stage1_instructions/` | `PROMPT1.md`, `STUDY_CONTEXT.md`, `DATA_GUIDE.md`, `RULES.md` | Discovery stage: three independent runs with identical prompts and inputs |
| `stage2_instructions/` | `PROMPT2.md`, `STUDY_CONTEXT.md`, `DATA_GUIDE.md`, `RULES.md` | Comparison stage: the 50 hypotheses accepted in ≥ 2 discovery runs and nominated to a provisional main set in ≥ 1 run |

- `PROMPT1.md` / `PROMPT2.md`: the exact task text pasted into Kosmos.
- `STUDY_CONTEXT.md`: experimental system and study design.
- `DATA_GUIDE.md`: the input files and how to interpret them (stage 2: the discovery-stage handoff).
- `RULES.md`: how evidence is evaluated and the output format.

The comparison stage used its own versions of the three supporting documents (`stage2_instructions/`). Every file
is byte-identical to the version supplied to Kosmos; `SHA256SUMS.txt` lists their checksums.

## Not included

The PerturbNMF input files listed in `DATA_GUIDE.md`, the discovery-stage outputs (hypothesis tables, arguments,
evidence records, public-data analyses, references) and the comparison-stage report and supporting outputs are not
part of this repository.
