# Study context

## Biological system
- Cells: TeloHAEC (ATCC CRL-4052), hTERT-immortalized human aortic endothelial cells
- Donors and sex: 23-year-old female
- Species and genome build: human, GRCh38
- Condition: unstimulated; a single condition

## Screen design
- Perturbation: CRISPRi Perturb-seq at high MOI, so many cells carry guides against more than one target
- Scale: 214,449 cells; 35,949 guides against 2,426 targets
- Library: genes and regulatory elements at coronary artery disease (CAD) GWAS loci; target types: genes, regulatory elements, and dual-gene "X-and-Y" targets
- Library chosen at disease risk loci: yes, coronary artery disease
- Controls: 'negative-control' guides are the reference arm for association tests. 'Safe-targeting' guides are tested as an ordinary target and serve as a calibration check.
- Analysis: gene expression decomposed with cNMF into K = 60 programs, in two separately fitted factorizations of the same cells: e8gpu (primary) and cpu2021 (secondary). Program numbers do not correspond between them. DATA_GUIDE.md describes the current handoff and original column meanings; P1_SCREEN_HANDOFF.md indexes the authoritative reported definitions and complete member/loading tables. Original bulk screen files are not required for Prompt 2.
- Significance: adj_pval < 0.05; Storey q-value, computed across all 145,560 target x program tests of each factorization's association table

## Generic machinery
- Programs dominated by these processes are generic for this study, not endothelial biology: ribosome and translation, mitochondria, ER stress, sterol synthesis, cell cycle, p53 response.

## Research question
- Which regulators control endothelial gene programs, and how could they explain the way CAD risk loci act through the endothelium?

## Interpretation boundary
- Two factorizations of the same cells assess factorization concordance, not independent replication.
- Unstimulated describes the absence of a stated experimental stimulus; it does not establish that the immortalized culture is physiologically quiescent or that the same state occurs in vivo.
- Program resemblance to another cell type is a hypothesis-generating observation, not proof of lineage identity, a temporal transition, EndMT or CAD mediation.
