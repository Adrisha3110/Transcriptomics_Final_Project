library(SummarizedExperiment)
library(edgeR)

dir.create("results", showWarnings = FALSE)

pbmc <- readRDS("data/pbmc_pb.rds")
print(assayNames(pbmc))

counts <- assay(pbmc, "CD56dim CD16+ NK")

samples <- data.frame(
  sample_id = colnames(counts),
  condition = as.character(pbmc$condition),
  group = as.character(pbmc$group_id),
  nk_counts_before_gene_filter = as.numeric(colSums(counts))
)

stopifnot(!anyNA(samples$condition), !anyDuplicated(samples$sample_id))

samples$status <- ifelse(
  samples$condition == "Severe", "Excluded: Severe",
  ifelse(samples$nk_counts_before_gene_filter == 0,
         "Excluded: empty NK library", "Included")
)

print(with(samples, table(group, status, useNA = "ifany")))
write.csv(samples, "results/sample_table.csv", row.names = FALSE)

keep <- samples$status == "Included"
nk_counts <- counts[, keep, drop = FALSE]
group <- factor(
  samples$group[keep],
  levels = c("HC", "Asymptomatic", "Moderate")
)

stopifnot(
  !anyNA(group),
  all(table(group) > 0),
  identical(colnames(nk_counts), samples$sample_id[keep])
)

gene_keep <- rowSums(nk_counts) > 50
filtered_counts <- nk_counts[gene_keep, , drop = FALSE]

y <- DGEList(counts = filtered_counts, group = group)
y <- calcNormFactors(y, method = "TMM")

sample_summary <- data.frame(
  sample_id = colnames(y),
  group = y$samples$group,
  library_size = y$samples$lib.size,
  tmm_factor = y$samples$norm.factors
)

write.csv(sample_summary, "results/tmm_sample_summary.csv", row.names = FALSE)
saveRDS(y, "results/pbmc1_nk_tmm.rds")

print(table(group))
cat("Genes before filtering:", nrow(nk_counts), "\n")
cat("Genes after filtering:", nrow(y), "\n")