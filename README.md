# Transcriptomics_Final_Project
Reproducing the PBMC1 pseudo-bulk RNA-seq analysis from You et al. (2023)
# PBMC1 Reproducibility Project

We are reproducing the PBMC1 pseudo-bulk RNA-seq analysis
from You et al. (2023), focusing on CD56dim CD16+ NK cells.

- Paper: https://doi.org/10.1186/s13059-023-02949-2
- Authors' code and processed data: https://github.com/YOU-k/voomByGroup

## Team roles

| Role | Team member | First deliverable |
| --- | --- | --- |
| A — Data preparation and exploration | Your name | Sample table and TMM-normalized R object |
| B — Differential expression | Teammate 1 | Five differential expression result tables |
| C — Validation and interpretation | Teammate 2 | Independent validation, Venn diagram, and GO results |

## Workflow

1. Role A verifies sample groups, filters genes, and performs TMM normalization.
2. Role B uses Role A's processed object for differential expression.
3. Role C validates Role B's results and compares them with the paper.
