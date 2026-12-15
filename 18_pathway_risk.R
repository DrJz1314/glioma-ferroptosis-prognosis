# ============================================================
# 18_pathway_risk.R
# 用途：Hallmark 通路活性（ssGSEA）与风险评分的相关性；TCGA 训练 + CGGA_693 验证
# 输入：data/processed/TCGA_expr.rds、TCGA_clinical.csv、val_CGGA693.rds
#       data/processed/msigdb_hallmark.csv（msigdbr collection H, 50 sets）
#       results/model/cox_model.rds
# 产物：results/tables/pathway_risk_correlation.csv
#       results/figures/Pathway_risk_lollipop.png、Pathway_risk_scatter.png
# ============================================================

suppressPackageStartupMessages({
  library(GSVA); library(ggplot2); library(dplyr)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

m <- readRDS("results/model/cox_model.rds")
hm <- read.csv("data/processed/msigdb_hallmark.csv", stringsAsFactors = FALSE)
gs <- split(hm$gene_symbol, hm$gs_name)
gs <- lapply(gs, unique)
say("Hallmark 基因集：", length(gs), "，基因数 ", nrow(hm))

# ---- TCGA：风险分（训练冻结参数）----
e <- readRDS("data/processed/TCGA_expr.rds")
cl <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
z <- sapply(m$genes, function(g) (e[g, ] - m$mu[g]) / m$sds[g])
risk_tcga <- as.numeric(z %*% m$beta)
names(risk_tcga) <- colnames(e)
risk_tcga <- risk_tcga[cl$sample]
say("TCGA 表达矩阵：", nrow(e), " × ", ncol(e), "；风险分与临床匹配 ", sum(!is.na(risk_tcga)), " 例")

# ---- CGGA693：5 基因队列内 z-score（同 validation 口径）----
cg <- readRDS("data/processed/val_CGGA693.rds")
ec <- cg$expr; g5 <- intersect(m$genes, rownames(ec))
zc <- t(scale(t(ec[g5, , drop = FALSE])))
beta5 <- m$beta[match(g5, m$genes)]
risk_cgga <- as.numeric(colSums(beta5 * zc, na.rm = TRUE)); names(risk_cgga) <- colnames(ec)
say("CGGA693：", ncol(ec), " 例，命中基因 ", length(g5), "/", length(m$genes),
    "（缺：", paste(setdiff(m$genes, g5), collapse = ", "), "）")

# ---- ssGSEA ----
run_ssgsea <- function(expr, label) {
  expr <- as.matrix(expr)
  expr <- expr[apply(expr, 1, function(x) sd(x, na.rm = TRUE) > 0), ]
  par <- ssgseaParam(exprData = expr, geneSets = gs, minSize = 10, maxSize = 500, normalize = TRUE)
  s <- gsva(par)
  say(label, " ssGSEA 完成：", nrow(s), " 通路 × ", ncol(s), " 样本")
  s
}
s_tcga <- run_ssgsea(e, "TCGA")
s_cgga <- run_ssgsea(ec, "CGGA693")

# ---- Spearman 相关 ----
cor_tab <- function(s, risk, cohort) {
  out <- lapply(rownames(s), function(p) {
    x <- s[p, ]; y <- risk[colnames(s)]
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 30) return(NULL)
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    data.frame(cohort = cohort, pathway = p, n = sum(ok), rho = unname(ct$estimate),
               P = ct$p.value, stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, out)
  d$P_adj <- p.adjust(d$P, method = "BH")
  d
}
c_tcga <- cor_tab(s_tcga, risk_tcga, "TCGA")
c_cgga <- cor_tab(s_cgga, risk_cgga, "CGGA693")
tab <- rbind(c_tcga, c_cgga)
write.csv(tab, "results/tables/pathway_risk_correlation.csv", row.names = FALSE)

wide <- merge(c_tcga[, c("pathway", "rho", "P_adj")],
              c_cgga[, c("pathway", "rho", "P_adj")],
              by = "pathway", suffixes = c("_TCGA", "_CGGA693"))
wide$direction_consistent <- sign(wide$rho_TCGA) == sign(wide$rho_CGGA693)
write.csv(wide, "results/tables/pathway_risk_correlation_wide.csv", row.names = FALSE)

say("")
say("== TCGA 中与风险分正相关最强的 10 条通路 ==")
print(head(c_tcga[order(-c_tcga$rho), c("pathway", "rho", "P_adj")], 10), row.names = FALSE)
say("== TCGA 中与风险分负相关最强的 10 条通路 ==")
print(head(c_tcga[order(c_tcga$rho), c("pathway", "rho", "P_adj")], 10), row.names = FALSE)
say("方向一致率（TCGA vs CGGA693，50 条）：", round(100 * mean(wide$direction_consistent), 1), "%")

# ---- 图 1：TCGA 中 rho 最大的 15 正 + 15 负，叠加 CGGA693 的 rho ----
top <- rbind(
  head(wide[order(-wide$rho_TCGA), ], 15),
  head(wide[order(wide$rho_TCGA), ], 15)
)
top$pathway <- sub("^HALLMARK_", "", top$pathway)
top$pathway <- factor(top$pathway, levels = sub("^HALLMARK_", "", rev(top$pathway[order(top$rho_TCGA)])))
p1 <- ggplot(top, aes(x = rho_TCGA, y = pathway)) +
  geom_col(aes(fill = rho_TCGA > 0), width = 0.7, alpha = 0.85) +
  geom_point(aes(x = rho_CGGA693), colour = "#1B4F72", size = 2) +
  geom_vline(xintercept = 0, colour = "grey30") +
  scale_fill_manual(values = c("TRUE" = "#C0392B", "FALSE" = "#2E86C1"), guide = "none") +
  labs(x = "Spearman rho (risk score vs ssGSEA)", y = NULL,
       title = "Hallmark pathways vs risk score (bars: TCGA; dots: CGGA693)") +
  theme_bw(base_size = 11)
ggsave("results/figures/Pathway_risk_lollipop.png", p1, width = 10.5, height = 8, dpi = 150)

p2 <- ggplot(wide, aes(x = rho_TCGA, y = rho_CGGA693)) +
  geom_point(aes(colour = direction_consistent), size = 2.2) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_smooth(method = "lm", se = FALSE, colour = "grey30", linewidth = 0.6) +
  scale_colour_manual(values = c("TRUE" = "#C0392B", "FALSE" = "#7F8C8D"), guide = "none") +
  labs(x = "Spearman rho in TCGA", y = "Spearman rho in CGGA693",
       title = "Pathway-risk correlations replicate across cohorts") +
  theme_bw(base_size = 11)
ggsave("results/figures/Pathway_risk_scatter.png", p2, width = 6.2, height = 6, dpi = 150)

saveRDS(s_tcga, "data/processed/ssgsea_hallmark_TCGA.rds")
saveRDS(s_cgga, "data/processed/ssgsea_hallmark_CGGA693.rds")
say("图已保存：results/figures/Pathway_risk_lollipop.png、Pathway_risk_scatter.png")
say("完成。")
