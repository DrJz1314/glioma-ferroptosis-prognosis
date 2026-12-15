# ============================================================
# 19_immune_validation.R
# 用途：免疫浸润交叉验证（方案 M8 的补充）
#   ① MCP-counter（10 群，TCGA + CGGA_693）
#   ② xCell（64 免疫/间质细胞类型 + 3 个综合评分，TCGA）
#   与前面 ssGSEA 13 群结果做方向一致性核对
# 输入：TCGA_expr.rds、TCGA_clinical.csv、val_CGGA693.rds、cox_model.rds
#       data/metadata/mcpcounter_genes.txt
# 产物：results/tables/immune_mcpcounter_tcga.csv、immune_mcpcounter_cgga693.csv
#       results/tables/immune_mcpcounter_diff.csv、immune_xcell_diff.csv
#       results/tables/immune_method_concordance.csv
#       results/figures/Immune_mcpcounter_boxes.png、Immune_xcell_boxes.png
# ============================================================

if (!dir.exists(".home")) dir.create(".home")
Sys.setenv(HOME = normalizePath(".home"))

suppressPackageStartupMessages({
  library(MCPcounter); library(xCell); library(ggplot2); library(dplyr); library(tidyr)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

expr <- readRDS("data/processed/TCGA_expr.rds")
cli  <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
m    <- readRDS("results/model/cox_model.rds")

# ---- 风险分（训练冻结公式）----
cli$OS_mon <- cli$OS / 30.44
cli$risk <- 0
for (k in seq_along(m$genes)) {
  g <- m$genes[k]
  cli$risk <- cli$risk + (as.numeric(expr[g, cli$sample]) - m$mu[g]) / m$sds[g] * m$beta[k]
}
cli$group <- factor(ifelse(cli$risk > m$cut_off, "High", "Low"), levels = c("Low", "High"))
cli$grade <- factor(cli$grade, levels = c("II", "III", "IV"))
cli$sex <- factor(cli$sex, levels = c("FEMALE", "MALE"))
cli$age10 <- suppressWarnings(as.numeric(cli$age)) / 10

# ---- MCP-counter ----
genes_mcp <- read.table("data/metadata/mcpcounter_genes.txt", sep = "\t", header = TRUE,
                        stringsAsFactors = FALSE, check.names = FALSE, quote = "\"")
say("MCP-counter 签名行：", nrow(genes_mcp), "；TCGA 矩阵：", nrow(expr), " × ", ncol(expr))
mcp_tcga <- MCPcounter.estimate(expression = expr, featuresType = "HUGO_symbols",
                                genes = genes_mcp, probesets = data.frame())
mcp_tcga <- t(mcp_tcga)
say("TCGA MCP-counter 完成：", nrow(mcp_tcga), " 样本 × ", ncol(mcp_tcga), " 群")
write.csv(mcp_tcga, "results/tables/immune_mcpcounter_tcga.csv", row.names = TRUE)

# CGGA_693 验证（5 基因队列内 z-score，同 validation 口径）
cg <- readRDS("data/processed/val_CGGA693.rds")
ec <- cg$expr
g5 <- intersect(m$genes, rownames(ec))
zc <- t(scale(t(ec[g5, , drop = FALSE])))
beta5 <- m$beta[match(g5, m$genes)]
risk_cg <- as.numeric(colSums(beta5 * zc, na.rm = TRUE)); names(risk_cg) <- colnames(ec)
mcp_cg <- t(MCPcounter.estimate(expression = ec, featuresType = "HUGO_symbols",
                                genes = genes_mcp, probesets = data.frame()))
say("CGGA_693 MCP-counter 完成：", nrow(mcp_cg), " 样本 × ", ncol(mcp_cg), " 群")
write.csv(mcp_cg, "results/tables/immune_mcpcounter_cgga693.csv", row.names = TRUE)

d_mcp <- cli[match(rownames(mcp_tcga), cli$sample), ]
d_mcp <- cbind(d_mcp[, c("sample", "risk", "group", "grade", "age10", "sex")], mcp_tcga)
d_cg <- data.frame(sample = colnames(ec), risk = risk_cg,
                   group = factor(ifelse(risk_cg > median(risk_cg), "High", "Low"), levels = c("Low", "High")))
d_cg <- cbind(d_cg[match(rownames(mcp_cg), d_cg$sample), ], mcp_cg)
write.csv(d_cg, "results/tables/immune_mcpcounter_cgga693_with_risk.csv", row.names = FALSE)

# 组间差异 + 校正（TCGA）
run_diff <- function(dat, cols, cohort, adj = TRUE) {
  out <- lapply(cols, function(ct) {
    x <- dat[[ct]]
    w <- suppressWarnings(wilcox.test(x[dat$group == "High"], x[dat$group == "Low"]))
    r <- suppressWarnings(cor.test(dat$risk, x, method = "spearman"))
    b <- NA_real_; p <- NA_real_
    if (adj) {
      dd <- data.frame(y = x, group = dat$group, grade = dat$grade,
                       age10 = dat$age10, sex = dat$sex)
      f <- lm(y ~ group + grade + age10 + sex, data = dd)
      s <- summary(f)$coefficients
      if ("groupHigh" %in% rownames(s)) { b <- s["groupHigh", 1]; p <- s["groupHigh", 4] }
    }
    data.frame(cohort = cohort, cell_type = ct,
               mean_high = mean(x[dat$group == "High"]), mean_low = mean(x[dat$group == "Low"]),
               delta = mean(x[dat$group == "High"]) - mean(x[dat$group == "Low"]),
               P_wilcox = w$p.value, rho = as.numeric(r$estimate), P_rho = r$p.value,
               beta_adj = b, P_adj = p, stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}
mcp_diff <- rbind(
  run_diff(d_mcp, colnames(mcp_tcga), "TCGA"),
  run_diff(d_cg, colnames(mcp_cg), "CGGA693", adj = FALSE)
)
mcp_diff$P_wilcox_BH <- NA
for (c in unique(mcp_diff$cohort)) {
  idx <- mcp_diff$cohort == c
  mcp_diff$P_wilcox_BH[idx] <- p.adjust(mcp_diff$P_wilcox[idx], "BH")
}
mcp_diff$P_adj_BH <- p.adjust(mcp_diff$P_adj, "BH")
write.csv(mcp_diff, "results/tables/immune_mcpcounter_diff.csv", row.names = FALSE)
say(""); say("== MCP-counter：TCGA 校正后显著 ==")
print(subset(mcp_diff, cohort == "TCGA" & P_adj_BH < 0.05)[, c("cell_type", "delta", "beta_adj", "P_adj", "P_adj_BH")], row.names = FALSE)

# ---- xCell（TCGA）----
say(""); say("开始 xCell（658 例），可能 5–15 分钟 ...")
xc <- tryCatch(xCellAnalysis(expr, rnaseq = TRUE, parallel.sz = 4), error = function(e) { say("xCell 失败：", conditionMessage(e)); NULL })
if (!is.null(xc)) {
  xc <- t(as.matrix(xc))
  say("TCGA xCell 完成：", nrow(xc), " 样本 × ", ncol(xc), " 细胞类型/评分")
  write.csv(xc, "results/tables/immune_xcell_tcga.csv", row.names = TRUE)
  d_xc <- cli[match(rownames(xc), cli$sample), ]
  d_xc <- cbind(d_xc[, c("sample", "risk", "group", "grade", "age10", "sex")], xc)
  xcell_diff <- run_diff(d_xc, colnames(xc), "TCGA", adj = TRUE)
  xcell_diff$P_adj_BH <- p.adjust(xcell_diff$P_adj, "BH")
  xcell_diff$P_wilcox_BH <- p.adjust(xcell_diff$P_wilcox, "BH")
  write.csv(xcell_diff, "results/tables/immune_xcell_diff.csv", row.names = FALSE)
  say(""); say("== xCell：校正后显著（前 12）==")
  xd <- subset(xcell_diff, !is.na(P_adj_BH))
  print(head(xd[order(xd$P_adj), c("cell_type", "delta", "beta_adj", "P_adj", "P_adj_BH")], 12), row.names = FALSE)
} else {
  xc <- NULL
}

# ---- 与前面 ssGSEA 13 群方向一致性 ----
ss <- read.csv("results/tables/immune_diff_adjusted.csv", stringsAsFactors = FALSE)
names(ss) <- c("cell_type", "beta_ssgsea", "P_ssgsea")[1:ncol(ss)]
map <- c("T cells" = "CD4+ T cell", "CD8 T cells" = "CD8+ T cell", "Cytotoxic lymphocytes" = "CD8+ T cell",
         "B lineage" = "B cell", "NK cells" = "NK cell", "Monocytic lineage" = "Monocyte",
         "Myeloid dendritic cells" = "Dendritic cell", "Neutrophils" = "Neutrophil",
         "Endothelial cells" = "Endothelial", "Fibroblasts" = "Fibroblast")
md <- subset(mcp_diff, cohort == "TCGA" & cell_type %in% names(map))
md$ssgsea_type <- map[md$cell_type]
conc <- merge(md[, c("ssgsea_type", "cell_type", "delta", "P_wilcox", "rho", "beta_adj", "P_adj")],
              ss, by.x = "ssgsea_type", by.y = "cell_type", suffixes = c("_mcp", "_ssgsea"))
write.csv(conc, "results/tables/immune_method_concordance.csv", row.names = FALSE)
say(""); say("== 方法一致性（ssGSEA vs MCP-counter，TCGA）==")
print(conc, row.names = FALSE)

# ---- 图 ----
plot_box <- function(dat, cols, title, fn) {
  pd <- dat %>% select(all_of(c("group", cols))) %>%
    pivot_longer(-group, names_to = "cell_type", values_to = "score")
  pd$cell_type <- factor(pd$cell_type, levels = cols)
  p <- ggplot(pd, aes(x = group, y = score, fill = group)) +
    geom_boxplot(outlier.size = 0.4, width = 0.65) +
    facet_wrap(~ cell_type, scales = "free_y", ncol = 5) +
    scale_fill_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
    labs(title = title, x = NULL, y = "Score") + theme_bw(base_size = 10) +
    theme(legend.position = "top")
  ggsave(fn, p, width = 12, height = 4.5, dpi = 150)
  fn
}
mcp_cells <- colnames(mcp_tcga)
plot_box(d_mcp, mcp_cells, "MCP-counter scores by risk group (TCGA)", "results/figures/Immune_mcpcounter_boxes.png")
xc_show <- c("ImmuneScore", "StromaScore", "MicroenvironmentScore", "CD8+ T-cells", "CD4+ T-cells",
             "B-cells", "NK cells", "Monocytes", "Macrophages", "Macrophages M2", "Dendritic cells",
             "Endothelial cells", "Fibroblasts", "Tregs")
if (!is.null(xc)) {
  xc_show <- intersect(xc_show, colnames(xc))
  if (length(xc_show)) plot_box(d_xc, xc_show, "xCell scores by risk group (TCGA)", "results/figures/Immune_xcell_boxes.png")
}
say("图已保存：Immune_mcpcounter_boxes.png、Immune_xcell_boxes.png（如 xCell 有结果）")
say("完成。")
