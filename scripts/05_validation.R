library(limma)
library(edgeR)
library(ggplot2)
library(dplyr)
library(tidyr)
library(VennDiagram)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(GO.db)

project_root <- normalizePath(
  if (file.exists("results/pbmc1_nk_tmm.rds")) "." else ".."
)

knitr::opts_knit$set(root.dir = project_root)

knitr::opts_chunk$set(
  echo = TRUE,
  message = FALSE,
  warning = TRUE
)

pbmc1_nk <- readRDS(
  file.path(project_root, "results/pbmc1_nk_tmm.rds")
)

sample_table <- read.csv(
  file.path(project_root, "results/sample_table.csv")
)

class(pbmc1_nk)
dim(pbmc1_nk)
head(sample_table)

included_samples <- sample_table[
  sample_table$status == "Included", ]

stopifnot(
  identical(colnames(pbmc1_nk$counts),
            included_samples$sample_id),
  identical(as.character(pbmc1_nk$samples$group),
            as.character(included_samples$group))
)

dim(pbmc1_nk)
table(pbmc1_nk$samples$group)

sample_table[sample_table$status != "Included", ]

# Extract gene symbols
gene_symbols <- rownames(pbmc1_nk$counts)

# Map gene symbols to Entrez IDs
gene_mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = gene_symbols,
  columns = "ENTREZID",
  keytype = "SYMBOL"
)

head(gene_mapping)

# Identify successfully mapped genes
mapped_symbols <- unique(
  gene_mapping$SYMBOL[!is.na(gene_mapping$ENTREZID)]
)

# Summarize mapping coverage
cat("Total gene symbols:", length(gene_symbols), "\n")

cat("Successfully mapped:", length(mapped_symbols), "\n")

cat("Unmapped:", sum(!gene_symbols %in% mapped_symbols), "\n")

cat("Mapping percentage:",
    round(100 * length(mapped_symbols) /
          length(gene_symbols), 2), "%\n")

# Remove missing and duplicate mapping records
valid_mapping <- unique(
  gene_mapping[!is.na(gene_mapping$ENTREZID), ]
)

# Check symbols with multiple Entrez IDs
symbol_frequency <- table(valid_mapping$SYMBOL)

ambiguous_symbols <- names(
  symbol_frequency[symbol_frequency > 1]
)

cat("Symbols with multiple Entrez IDs:",
    length(ambiguous_symbols), "\n")

# Check Entrez IDs shared by multiple symbols
entrez_frequency <- table(valid_mapping$ENTREZID)

shared_entrez <- names(
  entrez_frequency[entrez_frequency > 1]
)

cat("Shared Entrez IDs:",
    length(shared_entrez), "\n")

# Inspect unmapped gene symbols
unmapped_symbols <- setdiff(
  gene_symbols, mapped_symbols
)

head(unmapped_symbols, 20)

# Inspect ambiguous mappings
head(
  valid_mapping[
    valid_mapping$SYMBOL %in% ambiguous_symbols, ],
  20
)

# Prepare the mapped gene background for GO enrichment

gene_universe <- unique(valid_mapping$ENTREZID)

# Confirm the number of background genes

cat("GO background genes:", length(gene_universe), "\n")

# Save gene annotation mapping

write.csv(
  valid_mapping,
  file.path(project_root,
            "results/role_c/tables/gene_annotation.csv"),
  row.names = FALSE
)

# Save unmapped gene symbols

write.csv(
  data.frame(SYMBOL = unmapped_symbols),
  file.path(project_root,
            "results/role_c/tables/unmapped_genes.csv"),
  row.names = FALSE
)

# Confirm saved files

list.files(
  file.path(project_root, "results/role_c/tables")
)

# Define experimental groups
group <- factor(
  pbmc1_nk$samples$group,
  levels = c("HC", "Asymptomatic", "Moderate")
)

# Create design matrix
design <- model.matrix(~ 0 + group)

colnames(design) <- levels(group)
rownames(design) <- colnames(pbmc1_nk$counts)

# Display design matrix
design

# Define the comparison of interest
contrast <- limma::makeContrasts(
  Asymptomatic_vs_HC = Asymptomatic - HC,
  levels = design
)

# Display contrast matrix
contrast

# Check design matrix rank
qr(design)$rank

role_b_summary <- read.csv(
  file.path(project_root,
            "results/role_b/DE_counts_summary.csv")
)

role_b_status <- read.csv(
  file.path(project_root,
            "results/role_b/DE_status_all_methods.csv")
)

role_b_summary

dim(role_b_status)

head(role_b_status)

# Check total number of genes
cat("Role A genes:", length(gene_symbols), "\n")

cat("Role B genes:", nrow(role_b_status), "\n")

# Check whether both datasets contain the same genes
setequal(gene_symbols, role_b_status$gene)

# Check whether genes appear in the same order
identical(gene_symbols, role_b_status$gene)

# Check for duplicated gene symbols
anyDuplicated(role_b_status$gene)

# Identify genes missing from either dataset
setdiff(gene_symbols, role_b_status$gene)

setdiff(role_b_status$gene, gene_symbols)

# Confirm gene identities and uniqueness

stopifnot(
  anyDuplicated(gene_symbols) == 0,
  anyDuplicated(role_b_status$gene) == 0,
  setequal(gene_symbols, role_b_status$gene)
)

# Identify DE methods

methods <- setdiff(colnames(role_b_status), "gene")

# Extract gene-level status values

status_matrix <- as.matrix(role_b_status[, methods])

stopifnot(all(status_matrix %in% c(-1, 0, 1)))

# Independently calculate DE counts

validation_counts <- data.frame(
  Method = methods,
  Down = colSums(status_matrix == -1),
  Up = colSums(status_matrix == 1),
  Not_significant = colSums(status_matrix == 0),
  Total_DE = colSums(status_matrix != 0),
  row.names = NULL
)

# Match Role B's reported results

idx <- match(validation_counts$Method,
             role_b_summary$method)

stopifnot(!anyNA(idx))

validation_counts$Role_B_Total <-
  role_b_summary$Total[idx]

validation_counts$Difference <-
  validation_counts$Total_DE -
  validation_counts$Role_B_Total

validation_counts$Agreement <- ifelse(
  validation_counts$Difference == 0 &
  validation_counts$Down == role_b_summary$Down[idx] &
  validation_counts$Up == role_b_summary$Up[idx],
  "Match",
  "Mismatch"
)

validation_counts

# Use Role A's original processed data
y_c <- pbmc1_nk

# Construct the experimental design
group_c <- factor(y_c$samples$group)

design_c <- model.matrix(~ 0 + group_c)
colnames(design_c) <- levels(group_c)

# Define the contrast
contrast_c <- limma::makeContrasts(
  AvsH = Asymptomatic - HC,
  levels = design_c
)

# Independently estimate dispersions
y_c <- edgeR::estimateDisp(y_c, design_c)

# Fit the model
fit_lrt_c <- edgeR::glmFit(y_c, design_c)

# Perform likelihood ratio test
lrt_c <- edgeR::glmLRT(
  fit_lrt_c,
  contrast = contrast_c
)

# Identify significant DE genes
de_lrt_c <- limma::decideTests(
  lrt_c,
  adjust.method = "BH",
  p.value = 0.05
)

summary(de_lrt_c)

# Extract independently generated DE classifications
lrt_validation <- data.frame(
  gene = rownames(de_lrt_c),
  Role_C = as.vector(de_lrt_c)
)

# Match genes with Role B's results
idx_lrt <- match(
  lrt_validation$gene,
  role_b_status$gene
)

stopifnot(!anyNA(idx_lrt))

lrt_validation$Role_B <-
  role_b_status$edgeR_LRT[idx_lrt]

# Compare gene classifications
lrt_validation$Agreement <-
  lrt_validation$Role_C == lrt_validation$Role_B

# Summarize agreement
cat("Total genes compared:",
    nrow(lrt_validation), "\n")

cat("Matching genes:",
    sum(lrt_validation$Agreement), "\n")

cat("Discordant genes:",
    sum(!lrt_validation$Agreement), "\n")

cat("Agreement percentage:",
    round(mean(lrt_validation$Agreement) * 100, 2),
    "%\n")

# Inspect any discrepancies
head(
  lrt_validation[!lrt_validation$Agreement, ]
)

# Create data directory
dir.create(
  file.path(project_root, "data"),
  showWarnings = FALSE
)

# Use the same pinned commit as Role A and Role B
commit <- "38c8abfba1d329dcef9d099bc0351f8f293ac307"

vbg_url <- paste0(
  "https://raw.githubusercontent.com/YOU-k/voomByGroup/",
  commit,
  "/voomByGroup.R"
)

vbg_path <- file.path(
  project_root, "data/voomByGroup.R"
)

# Download the original function
if (!file.exists(vbg_path)) {
  download.file(
    vbg_url,
    destfile = vbg_path,
    mode = "wb"
  )
}

# Load the function
source(vbg_path)

# Confirm successful download and loading
file.exists(vbg_path)

is.function(voomByGroup)

# Use Role A's processed data
y_vbg_c <- pbmc1_nk

# Calculate effective library sizes
eff_lib_c <- y_vbg_c$samples$lib.size *
  y_vbg_c$samples$norm.factors

# Estimate group-specific mean-variance trends
v_vbg_c <- voomByGroup(
  y_vbg_c$counts,
  group = group_c,
  design = design_c,
  lib.size = eff_lib_c,
  plot = "none"
)

# Fit linear model
fit_vbg_c <- limma::lmFit(v_vbg_c, design_c)

# Apply contrast
fit_vbg_c <- limma::contrasts.fit(
  fit_vbg_c, contrast_c
)

# Perform empirical Bayes testing
fit_vbg_c <- limma::treat(
  fit_vbg_c, lfc = 0
)

# Identify differentially expressed genes
de_vbg_c <- limma::decideTests(
  fit_vbg_c,
  adjust.method = "BH",
  p.value = 0.05
)

# Summarize results
summary(de_vbg_c)

# Extract independently generated DE classifications
vbg_validation <- data.frame(
  gene = rownames(de_vbg_c),
  Role_C = as.vector(de_vbg_c)
)

# Match genes with Role B's results
idx_vbg <- match(
  vbg_validation$gene,
  role_b_status$gene
)

stopifnot(
  nrow(vbg_validation) == 9234,
  anyDuplicated(vbg_validation$gene) == 0,
  !anyNA(idx_vbg)
)

vbg_validation$Role_B <-
  role_b_status$voomByGroup[idx_vbg]

# Compare gene classifications
vbg_validation$Agreement <-
  vbg_validation$Role_C == vbg_validation$Role_B

# Summarize agreement
cat("Total genes compared:",
    nrow(vbg_validation), "\n")

cat("Matching genes:",
    sum(vbg_validation$Agreement), "\n")

cat("Discordant genes:",
    sum(!vbg_validation$Agreement), "\n")

cat("Agreement percentage:",
    round(mean(vbg_validation$Agreement) * 100, 2),
    "%\n")

# Inspect any discrepancies
head(
  vbg_validation[!vbg_validation$Agreement, ]
)

# Summarize independent validation results

validation_summary <- data.frame(
  Method = c("edgeR_LRT", "voomByGroup"),
  Genes_compared = c(
    nrow(lrt_validation),
    nrow(vbg_validation)
  ),
  Matching_genes = c(
    sum(lrt_validation$Agreement),
    sum(vbg_validation$Agreement)
  ),
  Discordant_genes = c(
    sum(!lrt_validation$Agreement),
    sum(!vbg_validation$Agreement)
  ),
  Agreement_percent = c(
    mean(lrt_validation$Agreement) * 100,
    mean(vbg_validation$Agreement) * 100
  )
)

validation_summary

# Define output directory
tables_dir <- file.path(
  project_root, "results/role_c/tables"
)

# Save validation summary
write.csv(
  validation_summary,
  file.path(tables_dir, "validation_summary.csv"),
  row.names = FALSE
)

# Save individual gene-level comparisons
write.csv(
  lrt_validation,
  file.path(tables_dir, "edgeR_LRT_validation.csv"),
  row.names = FALSE
)

write.csv(
  vbg_validation,
  file.path(tables_dir, "voomByGroup_validation.csv"),
  row.names = FALSE
)

# Confirm saved files
list.files(tables_dir)

# Select the four methods used in Figure S9a

venn_methods <- c(
  "voom",
  "voomQWB",
  "voomByGroup",
  "edgeR_QL"
)

# Extract significant genes (both up and down)

de_gene_sets <- lapply(
  venn_methods,
  function(m) {
    role_b_status$gene[role_b_status[[m]] != 0]
  }
)

names(de_gene_sets) <- venn_methods

# Confirm the number of DE genes per method

sapply(de_gene_sets, length)

# Identify genes shared by all four methods

common_de_genes <- Reduce(intersect, de_gene_sets)

cat("Genes shared by all four methods:",
    length(common_de_genes), "\n")

# Extract DE classifications

venn_status <- as.matrix(
  role_b_status[, venn_methods]
)

# Define a function to draw the Venn diagram

plot_venn <- function() {
  limma::vennDiagram(
    venn_status,
    include = "both",
    names = c(
      "voom", "voomQWB",
      "voomByGroup", "edgeR QL"
    ),
    circle.col = c(
      "#4477AA", "#228833",
      "#AA3377", "#EE7733"
    ),
    cex = c(1.2, 1, 0.8),
    lwd = 2
  )
}

# Display the Venn diagram
plot_venn()

# Define figure output directory
figures_dir <- file.path(
  project_root, "results/role_c/figures"
)

# Save high-resolution PNG
png(
  file.path(figures_dir, "Figure_S9a_Venn.png"),
  width = 2400,
  height = 2100,
  res = 300
)

plot_venn()
dev.off()

# Save PDF version
pdf(
  file.path(figures_dir, "Figure_S9a_Venn.pdf"),
  width = 8,
  height = 7
)

plot_venn()
dev.off()

# Calculate and compare gene overlaps

overlap_comparison <- data.frame(
  Finding = c(
    "Shared by all four methods",
    "voom genes missed by voomQWB",
    "voom genes missed by voomByGroup",
    "voomQWB genes missed by voomByGroup"
  ),
  Published = c(356, 0, 0, 1),
  Reproduced = c(
    length(Reduce(intersect, de_gene_sets)),
    length(setdiff(de_gene_sets$voom,
                   de_gene_sets$voomQWB)),
    length(setdiff(de_gene_sets$voom,
                   de_gene_sets$voomByGroup)),
    length(setdiff(de_gene_sets$voomQWB,
                   de_gene_sets$voomByGroup))
  )
)

overlap_comparison$Agreement <- ifelse(
  overlap_comparison$Published ==
    overlap_comparison$Reproduced,
  "Match",
  "Mismatch"
)

overlap_comparison

# Save comparison table

write.csv(
  overlap_comparison,
  file.path(tables_dir, "Figure_S9a_comparison.csv"),
  row.names = FALSE
)

# Confirm saved figures

list.files(figures_dir)

# Select the five original DE methods
go_methods <- c(
  "edgeR_LRT",
  "edgeR_QL",
  "voom",
  "voomQWB",
  "voomByGroup"
)

# Extract significantly upregulated genes
up_gene_sets <- lapply(
  go_methods,
  function(m) {
    role_b_status$gene[role_b_status[[m]] == 1]
  }
)

names(up_gene_sets) <- go_methods

# Convert gene symbols to Entrez IDs
up_entrez_sets <- lapply(
  up_gene_sets,
  function(genes) {
    unique(valid_mapping$ENTREZID[
      valid_mapping$SYMBOL %in% genes
    ])
  }
)

# Summarize mapping coverage for each method
go_mapping_summary <- data.frame(
  Method = go_methods,
  Upregulated = sapply(up_gene_sets, length),
  Mapped = sapply(up_entrez_sets, length),
  row.names = NULL
)

go_mapping_summary$Unmapped <-
  go_mapping_summary$Upregulated -
  go_mapping_summary$Mapped

go_mapping_summary

# Perform GO enrichment for each method
go_results <- lapply(
  up_entrez_sets,
  function(ids) {
    limma::goana(
      de = ids,
      universe = gene_universe,
      species = "Hs"
    )
  }
)

# Extract biological processes
go_bp_results <- lapply(
  go_results,
  function(x) {
    x <- x[x$Ont == "BP", ]
    x[order(x$P.DE), ]
  }
)

# Summarize significant GO terms
go_enrichment_summary <- data.frame(
  Method = names(go_bp_results),
  Significant_GO_terms = sapply(
    go_bp_results,
    function(x) sum(x$P.DE < 0.01, na.rm = TRUE)
  ),
  row.names = NULL
)

go_enrichment_summary

# Define the GO pathway of interest
ifng_go_id <- "GO:0060333"

# Extract pathway results for each method
ifng_comparison <- do.call(
  rbind,
  lapply(names(go_bp_results), function(m) {

    x <- go_bp_results[[m]]

    stopifnot(ifng_go_id %in% rownames(x))

    data.frame(
      Method = m,
      GO_ID = ifng_go_id,
      Pathway = x[ifng_go_id, "Term"],
      Background_genes = x[ifng_go_id, "N"],
      DE_genes = x[ifng_go_id, "DE"],
      P_value = x[ifng_go_id, "P.DE"]
    )
  })
)

# Determine significance
ifng_comparison$Significant <- ifelse(
  ifng_comparison$P_value < 0.01,
  "Yes",
  "No"
)

# Display pathway comparison
ifng_comparison

# Extract voomByGroup GO results
go_vbg <- go_bp_results$voomByGroup

# Select enriched interferon-related terms
# Retain the target pathway for comparison
go_plot_data <- go_vbg[
  (grepl("interferon", go_vbg$Term,
         ignore.case = TRUE) &
   go_vbg$P.DE < 0.01) |
   rownames(go_vbg) == "GO:0060333", ]

# Transform p-values
go_plot_data$LogP <- -log10(go_plot_data$P.DE)

# Generate horizontal bar chart
fig5b <- ggplot(
  go_plot_data,
  aes(x = reorder(Term, LogP),
      y = LogP, fill = LogP)
) +
  geom_col() +
  coord_flip() +
  scale_fill_viridis_c() +
  geom_hline(
    yintercept = 2,
    linetype = "dashed"
  ) +
  labs(
    title = "Interferon-related GO enrichment",
    subtitle = "voomByGroup: Asymptomatic vs HC",
    x = "GO Biological Processes",
    y = "-log10(P value)",
    fill = "-log10(P value)"
  ) +
  theme_bw()

fig5b

# Save figures
ggsave(
  file.path(figures_dir, "Figure_5b_GO.png"),
  fig5b, width = 10, height = 7, dpi = 300
)

ggsave(
  file.path(figures_dir, "Figure_5b_GO.pdf"),
  fig5b, width = 10, height = 7
)

v_voom_c <- limma::voom(
  pbmc1_nk, design_c, plot = FALSE
)

fit_voom_c <- limma::lmFit(
  v_voom_c, design_c
)

fit_voom_c <- limma::contrasts.fit(
  fit_voom_c, contrast_c
)

fit_voom_c <- limma::treat(
  fit_voom_c, lfc = 0
)

de_voom_c <- limma::decideTests(
  fit_voom_c,
  adjust.method = "BH",
  p.value = 0.05
)

summary(de_voom_c)

v_qwb_c <- limma::voomWithQualityWeights(
  pbmc1_nk,
  design_c,
  var.group = group_c
)

fit_qwb_c <- limma::lmFit(
  v_qwb_c, design_c
)

fit_qwb_c <- limma::contrasts.fit(
  fit_qwb_c, contrast_c
)

fit_qwb_c <- limma::treat(
  fit_qwb_c, lfc = 0
)

de_qwb_c <- limma::decideTests(
  fit_qwb_c,
  adjust.method = "BH",
  p.value = 0.05
)

summary(de_qwb_c)

fit_ql_c <- edgeR::glmQLFit(
  y_c,
  design_c,
  legacy = TRUE
)

ql_c <- edgeR::glmQLFTest(
  fit_ql_c,
  contrast = contrast_c
)

de_ql_c <- limma::decideTests(
  ql_c,
  adjust.method = "BH",
  p.value = 0.05
)

summary(de_ql_c)

# Collect independently generated DE results
independent_results <- list(
  edgeR_LRT = de_lrt_c,
  edgeR_QL = de_ql_c,
  voom = de_voom_c,
  voomQWB = de_qwb_c,
  voomByGroup = de_vbg_c
)

# Compare gene classifications with Role B
all_validation <- do.call(
  rbind,
  lapply(names(independent_results), function(m) {

    result <- independent_results[[m]]
    genes <- rownames(result)

    stopifnot(
      anyDuplicated(genes) == 0,
      setequal(genes, role_b_status$gene)
    )

    idx <- match(genes, role_b_status$gene)

    role_c <- as.vector(result)
    role_b <- role_b_status[[m]][idx]

    agreement <- role_c == role_b

    data.frame(
      Method = m,
      Genes_compared = length(genes),
      Role_B_DE = sum(role_b != 0),
      Role_C_DE = sum(role_c != 0),
      Matching_genes = sum(agreement),
      Discordant_genes = sum(!agreement),
      Agreement_percent = mean(agreement) * 100
    )
  })
)

all_validation

# Save complete validation summary
write.csv(
  all_validation,
  file.path(tables_dir, "validation_summary.csv"),
  row.names = FALSE
)

# Match published results with independently validated results

comparison_table <- data.frame(
  Method = all_validation$Method,
  Published_DE = role_b_summary$Paper[
    match(all_validation$Method, role_b_summary$method)
  ],
  Role_B_DE = all_validation$Role_B_DE,
  Role_C_DE = all_validation$Role_C_DE,
  Gene_agreement_percent = all_validation$Agreement_percent
)

# Calculate differences from the original paper
comparison_table$Difference <-
  comparison_table$Role_C_DE -
  comparison_table$Published_DE

comparison_table$Published_count_agreement <- ifelse(
  comparison_table$Difference == 0,
  "Exact match",
  "Discrepancy"
)

# Display final comparison
comparison_table

# Save final comparison table
write.csv(
  comparison_table,
  file.path(tables_dir,
            "Final_Reproducibility_Comparison.csv"),
  row.names = FALSE
)

# Save GO mapping summary
write.csv(
  go_mapping_summary,
  file.path(tables_dir, "GO_mapping_summary.csv"),
  row.names = FALSE
)

# Save enrichment summary
write.csv(
  go_enrichment_summary,
  file.path(tables_dir, "GO_enrichment_summary.csv"),
  row.names = FALSE
)

# Save interferon-gamma pathway comparison
write.csv(
  ifng_comparison,
  file.path(tables_dir, "Interferon_gamma_comparison.csv"),
  row.names = FALSE
)

# Save biological process results for each method
for (m in names(go_bp_results)) {
  go_table <- data.frame(
    GO_ID = rownames(go_bp_results[[m]]),
    go_bp_results[[m]]
  )

  write.csv(
    go_table,
    file.path(tables_dir, paste0("GO_BP_", m, ".csv")),
    row.names = FALSE
  )
}

# Confirm saved tables and figures
list.files(tables_dir)
list.files(figures_dir)

sessionInfo()

writeLines(
  capture.output(sessionInfo()),
  file.path(
    project_root,
    "results/role_c/session_info_role_c.txt"
  )
)
