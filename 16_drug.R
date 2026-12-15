# ============================================================
# 16_drug.R
# 用途：M12 药物敏感性预测（oncoPredict + GDSC2）
# 原理：用 GDSC2 细胞系（表达 + 药物 ln(IC50)）训练 ridge 模型，
#       再把 TCGA 658 例的表达投进去，得到每例每药的预测 IC50，
#       最后比较高风险组 vs 低风险组，找"高风险更敏感"的药
# 注意：结果是计算预测，只能写"候选/提示"，不能写"敏感/耐药"
# ============================================================

if (!dir.exists(".home")) dir.create(".home")
Sys.setenv(HOME = normalizePath(".home"))

suppressPackageStartupMessages({
  library(oncoPredict); library(ggplot2); library(patchwork)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

expr <- readRDS("data/processed/TCGA_expr.rds")
cli  <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
m    <- readRDS("results/model/cox_model.rds")
say("TCGA 训练矩阵：", nrow(expr), " 基因 × ", ncol(expr), " 样本")

# 复算风险分组（与 11_cox_model.R 完全一致的冻结算式）
cli$risk <- 0
for (k in seq_along(m$genes)) {
  g <- m$genes[k]
  cli$risk <- cli$risk + (as.numeric(expr[g, cli$sample]) - m$mu[g]) / m$sds[g] * m$beta[k]
}
cli$group <- factor(ifelse(cli$risk > m$cut_off, "High", "Low"), levels = c("Low", "High"))
say("高风险 ", sum(cli$group == "High"), " / 低风险 ", sum(cli$group == "Low"))

tr_expr <- readRDS("data/raw/GDSC/GDSC2_Expr (RMA Normalized and Log Transformed).rds")
tr_res  <- readRDS("data/raw/GDSC/GDSC2_Res.rds")
say("GDSC2 训练集：", nrow(tr_expr), " 基因 × ", nrow(tr_res), " 细胞系；", ncol(tr_res), " 种药物")

# ---------- 1. 预测 IC50 ----------
say("开始预测（198 种药 × 658 例，约需数分钟）…")
pred <- calcPhenotype(trainingExprData = tr_expr,
                      trainingPtype = tr_res,
                      testExprData = expr[, cli$sample, drop = FALSE],
                      batchCorrect = "standardize",
                      powerTransformPhenotype = TRUE,
                      removeLowVaryingGenes = 0.2,
                      removeLowVaringGenesFrom = "homogenizeData",
                      minNumSamples = 10,
                      selection = 1,          # 1 = ridge 常规选择法
                      parallel = TRUE, cores = 4,
                      printOutput = FALSE)
ic <- as.matrix(pred)
say("预测完成：", nrow(ic), " 样本 × ", ncol(ic), " 药物")
write.csv(ic, "results/tables/drug_IC50_predicted.csv", row.names = TRUE)

# ---------- 2. 高低风险组比较 ----------
grp <- cli$group[match(rownames(ic), cli$sample)]
res <- do.call(rbind, lapply(colnames(ic), function(d) {
  v <- as.numeric(ic[, d])
  w <- suppressWarnings(wilcox.test(v[grp == "High"], v[grp == "Low"]))
  data.frame(drug = d, mean_high = mean(v[grp == "High"]), mean_low = mean(v[grp == "Low"]),
             delta = mean(v[grp == "High"]) - mean(v[grp == "Low"]),
             P = w$p.value, row.names = NULL)
}))
res$P_adj <- p.adjust(res$P, method = "BH")
res <- res[order(res$P_adj), ]
write.csv(res, "results/tables/drug_risk_diff.csv", row.names = FALSE)
say("BH 校正后 P<0.05 的药物：", sum(res$P_adj < 0.05), " / ", nrow(res))
print(head(res, 10), digits = 3)

# ---------- 3. 图 ----------
top <- rbind(head(res[res$delta < 0, ], 10), head(res[res$delta > 0, ], 10))
top$label <- sub("_[0-9]+$", "", top$drug)
top$dir <- ifelse(top$delta < 0, "High risk more sensitive", "High risk less sensitive")
long <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) {
  d <- top$drug[i]
  data.frame(drug = d, label = top$label[i], dir = top$dir[i],
             group = grp, ic50 = as.numeric(ic[, d]))
}))
long$label <- factor(long$label, levels = unique(long$label[order(long$dir, long$ic50)]))

p1 <- ggplot(long[long$dir == "High risk more sensitive", ],
             aes(x = group, y = ic50, fill = group)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3) + facet_wrap(~ label, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
  labs(x = NULL, y = "Predicted IC50 (ln)", title = "Drugs more sensitive in high-risk group") +
  theme_bw(base_size = 9) + theme(legend.position = "none")
ggsave("results/figures/Drug_high_sensitive.png", p1, width = 10.5, height = 5.6, dpi = 300)

p2 <- ggplot(long[long$dir == "High risk less sensitive", ],
             aes(x = group, y = ic50, fill = group)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3) + facet_wrap(~ label, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
  labs(x = NULL, y = "Predicted IC50 (ln)", title = "Drugs less sensitive in high-risk group") +
  theme_bw(base_size = 9) + theme(legend.position = "none")
ggsave("results/figures/Drug_high_resistant.png", p2, width = 10.5, height = 5.6, dpi = 300)

p3 <- ggplot(head(res, 20), aes(x = delta, y = reorder(sub("_[0-9]+$", "", drug), delta),
                                fill = delta < 0)) +
  geom_col() + scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "#2E86C1"), guide = "none") +
  geom_vline(xintercept = 0) +
  labs(x = "High - Low (ln IC50)", y = NULL, title = "Top 20 drugs by risk-group difference") +
  theme_bw(base_size = 10)
ggsave("results/figures/Drug_delta_bar.png", p3, width = 7.6, height = 6.0, dpi = 300)

say("")
say("---- 验收 ----")
say("1) IC50 为 ln 尺度，负值代表更敏感；组间差异要看 delta 方向与 BH 校正后的 P；")
say("2) 看看 top 药物里有没有已进入 GBM 临床/试验的药（如替莫唑胺类、PI3K/mTOR 抑制剂）；")
say("3) 论文只能写「候选药物提示」，并注明为计算预测、需实验验证。")
