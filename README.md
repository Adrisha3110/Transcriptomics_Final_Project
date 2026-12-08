# Transcriptomics Final Project: PBMC1 Reproducibility Study

We are reproducing the PBMC1 pseudo-bulk RNA-seq analysis from You et al. (2023), focusing on CD56dim CD16+ natural killer (NK) cells and the comparison between **asymptomatic COVID-19 patients and healthy controls (HC)**.

- **Paper:** You Y, Dong X, Wee YK, et al. *Modeling group heteroscedasticity in single-cell RNA-seq pseudo-bulk data.* Genome Biology 2023; 24:107. https://doi.org/10.1186/s13059-023-02949-2
- **Authors' code and processed data:** https://github.com/YOU-k/voomByGroup
- **Original dataset:** Zhao et al. (2021), CNSA accession CNP0001250

## Team roles

| Role | Team member | Main deliverables |
| --- | --- | --- |
| A: Data preparation and exploration | Adrisha | Sample table, TMM-normalized R object, BCV, MDS and mean-variance plots (Fig. 1c, Fig. 2) |
| B: Differential expression | Suhani | DE results for five methods, DE counts vs paper (Fig. 5a), software versions |
| C: Validation and interpretation | Chinazo | Independent validation, Venn diagram (Fig. S9a), GO enrichment (Fig. 5b), comparison with the paper |

## Repository structure

```
Transcriptomics_Final_Project/
├── scripts/
│   ├── 00_download_inputs.R       # downloads authors' data and voomByGroup.R (pinned commit)
│   ├── 01_prepare_data.R          # Role A: NK counts, sample filtering, gene filtering, TMM
│   ├── 02_explore_variability.R   # Role A: MDS, BCV, voom / voomQWB / voomByGroup trends
│   ├── 03_filter_sensitivity.R    # Role A: gene filtering sensitivity analysis
│   └── 04_de_analysis.R           # Role B: five DE methods, result tables, Fig. 5a
├── results/
│   ├── pbmc1_nk_tmm.rds           # Role A: processed DGEList (input for Roles B and C)
│   ├── ...                        # Role A tables and figures
│   ├── filter_sensitivity/        # Role A sensitivity results
│   └── role_b/                    # Role B outputs
└── README.md
```

The `data/` folder is **not** stored in this repository. It is recreated by running `scripts/00_download_inputs.R`.

## How to reproduce

1. Clone or download this repository and open it as an **RStudio Project**, so the working directory contains `scripts/` and `results/`.
2. Run the scripts in order:
   1. `scripts/00_download_inputs.R`
   2. `scripts/01_prepare_data.R`
   3. `scripts/02_explore_variability.R`
   4. `scripts/03_filter_sensitivity.R`
   5. `scripts/04_de_analysis.R`
3. Required R packages: `SummarizedExperiment`, `limma`, `edgeR`, `statmod`, `ggplot2` (and `org.Hs.eg.db` for GO analysis).

## Workflow

1. **Role A** verifies sample groups, filters genes (total count > 50), applies TMM normalization, and explores group variability.
2. **Role B** uses Role A's processed object to run voom, voomQWB, voomByGroup, edgeR LRT and edgeR QL.
3. **Role C** independently validates Role B's results, performs Venn and GO analyses, and compares all results with the paper.

---

## Role A: Data preparation and exploration (Adrisha)

**Scripts:** `01_prepare_data.R`, `02_explore_variability.R`, `03_filter_sensitivity.R`

- Input: authors' pseudo-bulk object `pbmc_pb.rds`, assay `CD56dim CD16+ NK` (16 samples).
- The single Severe sample was excluded, leaving **15 samples: HC 3, Asymptomatic 7, Moderate 5**.
- Genes with total count > 50 were kept (**9,234 genes**), followed by TMM normalization.
- Outputs: `pbmc1_nk_tmm.rds`, `sample_table.csv`, `tmm_sample_summary.csv`, `common_bcv_by_group.csv`, `voomqwb_group_weights.csv`, Fig. 1c and Fig. 2 reproductions, `session_info_role_a.txt`.

**Group variability vs paper**

| Group | BCV (paper) | BCV (ours) | voomQWB weight (paper) | voomQWB weight (ours) |
| --- | --- | --- | --- | --- |
| HC | 0.154 | 0.154 | 1.27 | 1.27 |
| Asymptomatic | 0.241 | 0.204 | just under 1 | 0.96 |
| Moderate | 0.216 | 0.217 | just under 1 | 0.92 |

The HC and Moderate BCVs reproduce the paper. The Asymptomatic BCV differs, most likely because the paper's Fig. 1c used a larger sample set than the shared data (which contains only one Severe sample). Healthy controls remain the least variable group, as reported.

---

## Role B: Differential expression analysis (Suhani)

**Script:** `scripts/04_de_analysis.R`
**Input:** `results/pbmc1_nk_tmm.rds`
**Outputs:** `results/role_b/`

### Methods
- Design matrix `~0 + group` with all three groups; contrast **Asymptomatic − HC**.
- **voom**, **voomQWB** (`voomWithQualityWeights`, `var.group = group`) and **voomByGroup**, each followed by `lmFit` → `contrasts.fit` → `treat(lfc = 0)` → `decideTests` (BH-adjusted p < 0.05).
- **edgeR LRT:** `estimateDisp` → `glmFit` → `glmLRT`.
- **edgeR QL:** `glmQLFit(legacy = TRUE)` → `glmQLFTest`, reproducing the edgeR 3.x method used in the paper. The edgeR 4 default (`legacy = FALSE`) was also run for comparison.

### Results: number of DE genes (Asymptomatic vs HC)

| Method | Down | Up | Total | Paper |
| --- | --- | --- | --- | --- |
| voomByGroup | 402 | 478 | 880 | 880 |
| voomQWB | 327 | 392 | 719 | 719 |
| edgeR LRT | 303 | 369 | 672 | 664 |
| voom | 211 | 242 | 453 | 453 |
| edgeR QL (legacy) | 160 | 243 | 403 | 403 |
| edgeR QL (edgeR 4 default) | 179 | 262 | 441 | – |

- Four of five methods reproduced the published counts exactly; edgeR LRT differed by 8 genes (1.2%). Alternative dispersion settings did not recover 664, so this likely reflects edgeR version changes.
- edgeR QL requires `legacy = TRUE` in edgeR 4 to reproduce the paper; the new default gives 441 DE genes.

### Output files (`results/role_b/`)
- `DE_<method>_AvsH.csv`: full results per method (gene, logFC, AveExpr, PValue, FDR, status)
- `DE_status_all_methods.csv`: status for all methods (1 = up, −1 = down, 0 = not significant); input for Role C
- `DE_counts_summary.csv`: DE counts vs paper
- `fig5a_DE_counts_reproduced.pdf` / `.png`: reproduction of Fig. 5a
- `session_info_role_b.txt`: software versions

---

## Role C: Validation and interpretation (Chinazo)

*In progress.* Planned outputs:
- Independent re-run of key DE steps to validate Role B's results
- Venn diagram of DE gene overlap (Fig. S9a; paper: 356 genes shared)
- GO enrichment of upregulated genes with `goana()` (Fig. 5b; paper: interferon-gamma-mediated signaling pathway significant only with voomByGroup)
- Comparison table of all reproduced results vs the paper

---

## Software

| | Paper | This study |
| --- | --- | --- |
| R | 4.1.3 | 4.5.1 |
| limma | 3.50.0 | 3.64.3 |
| edgeR | 3.36.0 | 4.6.3 |
| ggplot2 | 3.3.5 | 4.0.0 |

Full session information: `results/session_info_role_a.txt` and `results/role_b/session_info_role_b.txt`.

## Project status

| Stage | Status |
| --- | --- |
| Role A: data preparation and exploration | Done |
| Role B: differential expression | Done |
| Role C: validation, Venn, GO, comparison | In progress |
| Report and presentation | To do |
