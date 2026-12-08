library(edgeR)
library(limma)

source("data/voomByGroup.R")

y <- readRDS("results/pbmc1_nk_tmm.rds")
group <- y$samples$group
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

group_colours <- c(
  HC = "#7570B3",
  Asymptomatic = "#1B9E77",
  Moderate = "#E7298A"
)

# Fig. 1c-style MDS plot
pdf("results/fig1c_mds.pdf", width = 7, height = 5)
plotMDS(
  y,
  col = unname(group_colours[as.character(group)]),
  pch = 19,
  main = "PBMC1 NK samples by group"
)
legend("topright", names(group_colours), col = group_colours,
       pch = 19, bty = "n")
dev.off()

# Fig. 1c-style BCV summary, using the same calculation as voomByGroup
bcv <- vapply(levels(group), function(g) {
  subset <- DGEList(y$counts[, group == g, drop = FALSE])
  sqrt(estimateCommonDisp(subset)$common.dispersion)
}, numeric(1))

write.csv(
  data.frame(group = names(bcv), common_BCV = unname(bcv)),
  "results/common_bcv_by_group.csv",
  row.names = FALSE
)

pdf("results/fig1c_common_bcv.pdf", width = 7, height = 5)
barplot(bcv, col = group_colours[names(bcv)],
        ylab = "Common BCV", main = "Biological variability by group")
dev.off()

# Fig. 2a: voomQWB group weights
qwb <- voomWithQualityWeights(y, design = design, var.group = group)
weight_by_group <- tapply(qwb$targets$sample.weights, group, mean)

write.csv(
  data.frame(group = names(weight_by_group),
             weight = as.numeric(weight_by_group)),
  "results/voomqwb_group_weights.csv",
  row.names = FALSE
)

pdf("results/fig2a_group_weights.pdf", width = 7, height = 5)
barplot(
  weight_by_group,
  col = group_colours[names(weight_by_group)],
  ylim = c(0, max(1, weight_by_group) * 1.15),
  ylab = "Group weight"
)
abline(h = 1, lty = 2)
dev.off()

# Fig. 2b: pooled voom trend
pdf("results/fig2b_pooled_voom_trend.pdf", width = 7, height = 5)
pooled <- voom(y, design = design, plot = TRUE, save.plot = TRUE)
dev.off()

# Fig. 2c: adjust the pooled curve by each group's precision weight
trend <- pooled$voom.line
adjusted <- outer(trend$y, as.numeric(weight_by_group)^(-1 / 4))

pdf("results/fig2c_adjusted_voomqwb_trends.pdf", width = 7, height = 5)
matplot(
  trend$x, adjusted, type = "l", lty = 1, lwd = 2,
  col = group_colours[names(weight_by_group)],
  xlab = "Average log-count",
  ylab = "Square-root residual standard deviation"
)
legend("topright", names(weight_by_group),
       col = group_colours[names(weight_by_group)], lty = 1, bty = "n")
dev.off()

# Fig. 2d–g: individual and combined voomByGroup trends
pdf("results/fig2d_g_voombygroup_trends.pdf", width = 7, height = 5)
vbg <- voomByGroup(y, design = design, group = group,
                   plot = "all", dynamic = NULL)
dev.off()

writeLines(capture.output(sessionInfo()), "results/session_info_role_a.txt")
