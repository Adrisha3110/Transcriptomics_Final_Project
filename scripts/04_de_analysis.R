# =====================================================================
# 04_de_analysis.R
# Role B: Differential expression analysis (Suhani)
# Reproducing You et al. (2023) Genome Biology 24:107, PBMC1 NK cells
# =====================================================================

library(limma)
library(edgeR)

# ---- 1. Load Role A's processed data (filtered + TMM) ----
y <- readRDS("results/pbmc1_nk_tmm.rds")

# ---- 2. Load the authors' voomByGroup function ----
# Downloaded from a pinned commit of YOU-k/voomByGroup by Role A's script
if (!file.exists("data/voomByGroup.R")) source("scripts/00_download_inputs.R")
source("data/voomByGroup.R")

# ---- 3. Folder for Role B outputs ----
dir.create("results/role_b", showWarnings = FALSE)
# ---- 4. Design matrix and contrast (all 3 groups, as in the paper) ----
group  <- y$samples$group
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
contr  <- makeContrasts(AvsH = Asymptomatic - HC, levels = design)

# Effective library sizes (raw library size x TMM factor)
eff.lib <- y$samples$lib.size * y$samples$norm.factors

# Authors' limma pipeline: fit -> contrast -> treat(lfc = 0)
run_limma <- function(v) {
  fit <- lmFit(v, design)
  fit <- contrasts.fit(fit, contr)
  treat(fit, lfc = 0)
}

# ---- 5. voom (one trend for all samples) ----
v_voom   <- voom(y, design)
fit_voom <- run_limma(v_voom)

# ---- 6. voomQWB (group-blocked quality weights) ----
v_qwb   <- voomWithQualityWeights(y, design, var.group = group)
fit_qwb <- run_limma(v_qwb)

# ---- 7. voomByGroup (separate trend per group) ----
v_vbg   <- voomByGroup(y$counts, group = group, design = design,
                       lib.size = eff.lib, plot = "none")
fit_vbg <- run_limma(v_vbg)

# ---- 8. Count DE genes (Asymptomatic vs HC, adj. p < 0.05) ----
de_voom_methods <- sapply(
  list(voom = fit_voom, voomQWB = fit_qwb, voomByGroup = fit_vbg),
  function(f) summary(decideTests(f))[, "AvsH"]
)
de_voom_methods
# ---- 9. edgeR: estimate dispersions ----
y <- estimateDisp(y, design)

# ---- 10. edgeR LRT ----
fit_lrt <- glmFit(y, design)
lrt     <- glmLRT(fit_lrt, contrast = contr)

# ---- 11. edgeR QL ----
# legacy = TRUE reproduces the edgeR 3.x method used in the paper
fit_ql_legacy <- glmQLFit(y, design, legacy = TRUE)
ql_legacy     <- glmQLFTest(fit_ql_legacy, contrast = contr)

# edgeR 4 default method (for comparison: does the version matter?)
fit_ql_v4 <- glmQLFit(y, design)
ql_v4     <- glmQLFTest(fit_ql_v4, contrast = contr)

# ---- 12. Count DE genes (adj. p < 0.05) ----
de_edger <- sapply(
  list(edgeR_LRT = lrt, edgeR_QL_legacy = ql_legacy, edgeR_QL_v4 = ql_v4),
  function(r) summary(decideTests(r))[, 1]
)
de_edger
# ---- 13. Result tables (same columns for every method) ----
res_limma <- function(fit) {
  tt <- topTreat(fit, coef = 1, number = Inf, sort.by = "none")
  data.frame(gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$AveExpr,
             PValue = tt$P.Value, FDR = tt$adj.P.Val,
             status = as.vector(decideTests(fit)))
}
res_edger <- function(r) {
  tt <- topTags(r, n = Inf, sort.by = "none")$table
  data.frame(gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$logCPM,
             PValue = tt$PValue, FDR = tt$FDR,
             status = as.vector(decideTests(r)))
}

results_list <- list(
  edgeR_LRT   = res_edger(lrt),
  edgeR_QL    = res_edger(ql_legacy),
  voom        = res_limma(fit_voom),
  voomQWB     = res_limma(fit_qwb),
  voomByGroup = res_limma(fit_vbg),
  edgeR_QL_v4 = res_edger(ql_v4)
)

for (m in names(results_list)) {
  write.csv(results_list[[m]],
            file.path("results/role_b", paste0("DE_", m, "_AvsH.csv")),
            row.names = FALSE)
}

# ---- 14. Combined status file (for Role C: Venn + GO) ----
# status: 1 = up in Asymptomatic, -1 = down, 0 = not significant
status_mat <- sapply(results_list, function(d) d$status)
genes <- results_list$voom$gene
stopifnot(all(sapply(results_list, function(d) identical(d$gene, genes))))
write.csv(data.frame(gene = genes, status_mat),
          "results/role_b/DE_status_all_methods.csv", row.names = FALSE)

# ---- 15. DE counts summary vs paper ----
de_summary <- data.frame(
  method = names(results_list),
  Down   = colSums(status_mat == -1),
  Up     = colSums(status_mat == 1)
)
de_summary$Total <- de_summary$Down + de_summary$Up
de_summary$Paper <- c(664, 403, 453, 719, 880, NA)
write.csv(de_summary, "results/role_b/DE_counts_summary.csv", row.names = FALSE)
de_summary

# ---- 16. Fig 5a reproduction ----
library(ggplot2)
five <- c("edgeR_LRT", "edgeR_QL", "voom", "voomQWB", "voomByGroup")
plot_df <- data.frame(
  method    = factor(rep(five, 2), levels = five),
  direction = rep(c("Down", "Up"), each = 5),
  n         = c(de_summary[five, "Down"], de_summary[five, "Up"])
)
p <- ggplot(plot_df, aes(method, n, fill = direction)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c(Down = "#9ecae1", Up = "#2171b5")) +
  labs(x = NULL, y = "Number of DE genes", fill = NULL,
       title = "Asymptomatic vs HC, CD56dim CD16+ NK cells (adj. p < 0.05)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("results/role_b/fig5a_DE_counts_reproduced.pdf", p, width = 6.5, height = 4.5)
ggsave("results/role_b/fig5a_DE_counts_reproduced.png", p, width = 6.5, height = 4.5, dpi = 300)
p

# ---- 17. Software versions ----
writeLines(capture.output(sessionInfo()), "results/role_b/session_info_role_b.txt")
list.files("results/role_b")