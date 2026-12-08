library(SummarizedExperiment)
library(edgeR)
library(limma)

source("data/voomByGroup.R")

output_dir <- "results/filter_sensitivity"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Use the same samples as the primary analysis.
primary <- readRDS("results/pbmc1_nk_tmm.rds")
pbmc <- readRDS("data/pbmc_pb.rds")
counts <- assay(pbmc, "CD56dim CD16+ NK")[, colnames(primary), drop = FALSE]
group <- primary$samples$group

stopifnot(identical(colnames(counts), colnames(primary)))

# Apply the alternative gene filter, then recalculate TMM.
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

y <- DGEList(counts = counts, group = group)
keep <- filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")

# Repeat the common BCV calculation from the primary analysis.
bcv <- vapply(levels(group), function(g) {
  group_counts <- DGEList(y$counts[, group == g, drop = FALSE])
  sqrt(estimateCommonDisp(group_counts)$common.dispersion)
}, numeric(1))

primary_bcv <- read.csv("results/common_bcv_by_group.csv")
comparison <- data.frame(
  group = names(bcv),
  primary_BCV = primary_bcv$common_BCV[match(names(bcv), primary_bcv$group)],
  filterByExpr_BCV = unname(bcv)
)

write.csv(
  comparison,
  file.path(output_dir, "bcv_comparison.csv"),
  row.names = FALSE
)

pdf(file.path(output_dir, "voombygroup_trends.pdf"), width = 7, height = 5)
vbg <- voomByGroup(y, design = design, group = group, plot = "combine")
dev.off()

cat("Primary filter:", nrow(primary), "genes\n")
cat("filterByExpr:", nrow(y), "genes\n")
print(comparison, row.names = FALSE)