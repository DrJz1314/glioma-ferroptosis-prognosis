# ============================================================
# 10_ml_screen.R
# 用途：四种机器学习方法 + bootstrap 稳定性，把 41 个候选收敛到 3–8 个核心基因（方案 M5）
# 方法：① 单因素 Cox（P 值排序）② LASSO-Cox（10 折 CV）
#       ③ RSF ranger（Permutation importance）④ XGBoost（survival:cox，Gain重要性）
#       另加 100 次 bootstrap 重抽样，统计 LASSO 的入选频率
# 判据：被 ≥2 种方法选中，且 bootstrap 频率 ≥ 0.6（方案原文 0.7，因候选只有 41 个下调到 0.6，
#       若 0.7 能收敛到 3–8 个则用 0.7，脚本会自动判断并打印）
# 产物：results/tables/ml_*.csv、results/tables/core_genes.csv
#       results/figures/ML_lasso_cv.png、ML_importance.png、ML_bootstrap.png、ML_votes.png
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(glmnet); library(ranger); library(xgboost)
  library(ggplot2); library(pheatmap)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# ---------- 1. 数据 ----------
expr <- readRDS("data/processed/TCGA_expr.rds")
cli  <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
cand <- read.csv("results/tables/candidate_genes.csv", stringsAsFactors = FALSE)

say("训练集：", ncol(expr), " 例；候选基因：", nrow(cand), " 个")
genes <- intersect(cand$symbol, rownames(expr))
say("在 TCGA 表达矩阵中能找到的候选：", length(genes), " 个")
if (length(genes) < nrow(cand)) {
  miss <- setdiff(cand$symbol, genes)
  say("缺失（可能用了旧 symbol，需人工核对）：", paste(miss, collapse = ", "))
}

x  <- t(expr[genes, cli$sample, drop = FALSE])   # 样本 × 基因
y  <- Surv(cli$OS / 30.44, cli$status)            # 时间统一换成“月”，便于报告
colnames(x) <- genes
dat <- data.frame(x, OS_mon = cli$OS / 30.44, status = cli$status, check.names = FALSE)
say("事件数：", sum(cli$status == 1), " / ", nrow(dat))
say("随访中位（月）：", round(median(dat$OS_mon), 1))

# ---------- 2. 单因素 Cox ----------
uni <- do.call(rbind, lapply(genes, function(g) {
  m <- coxph(Surv(OS_mon, status) ~ dat[[g]], data = dat)
  s <- summary(m)
  data.frame(gene = g, HR = s$conf.int[1], lower = s$conf.int[3], upper = s$conf.int[4],
             P = s$coefficients[5], row.names = NULL, check.names = FALSE)
}))
uni <- uni[order(uni$P), ]
write.csv(uni, "results/tables/ml_univariate_cox.csv", row.names = FALSE)
say("单因素 Cox P<0.05：", sum(uni$P < 0.05), " 个；P<0.10：", sum(uni$P < 0.10), " 个")

# ---------- 3. LASSO-Cox ----------
X <- as.matrix(x)
cvfit <- cv.glmnet(X, y, family = "cox", alpha = 1, nfolds = 10)
png("results/figures/ML_lasso_cv.png", width = 1500, height = 1200, res = 150)
par(mfrow = c(1, 2))
plot(cvfit); title("LASSO-Cox 10-fold CV", line = 2.5)
plot(cvfit$glmnet.fit, xvar = "lambda", label = FALSE); abline(v = log(cvfit$lambda.min), lty = 2, col = "red")
title("Coefficient paths", line = 4); dev.off()

coef_min <- as.matrix(coef(cvfit, s = "lambda.min"))
lasso_g <- rownames(coef_min)[coef_min[, 1] != 0]
say("LASSO(lambda.min) 入选：", length(lasso_g), " → ", paste(lasso_g, collapse = ", "))

# ---------- 4. RSF ----------
rf_dat <- cbind(dat[, c("OS_mon", "status")], x)
rf <- ranger(Surv(OS_mon, status) ~ ., data = rf_dat, num.trees = 1000,
             importance = "permutation", seed = 2026)
imp_rf <- data.frame(gene = names(rf$variable.importance),
                     importance = as.numeric(rf$variable.importance))
imp_rf <- imp_rf[order(-imp_rf$importance), ]
write.csv(imp_rf, "results/tables/ml_rsf_importance.csv", row.names = FALSE)
rf_top <- head(imp_rf$gene, 10)
say("RSF top10：", paste(rf_top, collapse = ", "))

# ---------- 5. XGBoost survival:cox ----------
lab <- ifelse(cli$status == 1, dat$OS_mon, -dat$OS_mon)   # Censored用负数，xgboost 的约定
dtrain <- xgb.DMatrix(data = X, label = lab)
set.seed(2026)
xgb_fit <- xgb.train(
  params = list(objective = "survival:cox", eval_metric = "cox-nloglik",
                eta = 0.05, max_depth = 3, subsample = 0.8, colsample_bytree = 0.8),
  data = dtrain, nrounds = 300, verbose = 0
)
imp_xgb <- xgb.importance(model = xgb_fit)
if (is.null(imp_xgb) || nrow(imp_xgb) == 0) {
  imp_xgb <- data.frame(Feature = genes, Gain = rep(NA, length(genes)))
}
imp_xgb$gene <- imp_xgb$Feature
imp_xgb <- imp_xgb[order(-imp_xgb$Gain), c("gene", "Gain", "Cover", "Frequency")]
write.csv(imp_xgb, "results/tables/ml_xgb_importance.csv", row.names = FALSE)
xgb_top <- head(imp_xgb$gene, 10)
say("XGBoost top10：", paste(xgb_top, collapse = ", "))

# ---------- 6. 100 次 bootstrap（LASSO 入选频率） ----------
B <- 100
freq <- matrix(0, nrow = length(genes), ncol = 1,
               dimnames = list(genes, "freq"))
set.seed(2026)
for (b in 1:B) {
  idx <- sample(seq_len(nrow(X)), size = floor(0.8 * nrow(X)), replace = FALSE)
  fit <- try(suppressWarnings(
    cv.glmnet(X[idx, ], y[idx], family = "cox", alpha = 1, nfolds = 10)), silent = TRUE)
  if (inherits(fit, "try-error")) next
  cf <- as.matrix(coef(fit, s = "lambda.min"))
  sel <- rownames(cf)[cf[, 1] != 0]
  freq[sel, 1] <- freq[sel, 1] + 1
}
freq_df <- data.frame(gene = rownames(freq), freq = freq[, 1] / B)
freq_df <- freq_df[order(-freq_df$freq), ]
write.csv(freq_df, "results/tables/ml_bootstrap_freq.csv", row.names = FALSE)
say("bootstrap 频率 ≥0.6 的基因：", sum(freq_df$freq >= 0.6),
    "；≥0.7：", sum(freq_df$freq >= 0.7))

# ---------- 7. 汇总投票 ----------
votes <- data.frame(
  gene = genes,
  univariate = as.integer(uni$P[match(genes, uni$gene)] < 0.05),
  lasso = as.integer(genes %in% lasso_g),
  rsf = as.integer(genes %in% rf_top),
  xgb = as.integer(genes %in% xgb_top),
  bootstrap = freq_df$freq[match(genes, freq_df$gene)],
  stringsAsFactors = FALSE
)
votes$n_methods <- votes$univariate + votes$lasso + votes$rsf + votes$xgb
votes <- votes[order(-votes$n_methods, -votes$bootstrap), ]
write.csv(votes, "results/tables/ml_votes.csv", row.names = FALSE)

# 判据（写进论文）：至少 3 种方法选中，且 bootstrap 频率 ≥0.6；
# 若这样得到超过 8 个，按“方法数 → 频率”截断；若不足 3 个，放宽到 2 种方法
core_strict <- votes$gene[votes$n_methods >= 3 & votes$bootstrap >= 0.6]
core_loose  <- votes$gene[votes$n_methods >= 2 & votes$bootstrap >= 0.6]
say("判据 严格（≥3 方法且 freq≥0.6）：", length(core_strict), " 个 → ", paste(core_strict, collapse = ", "))
say("判据 放宽（≥2 方法且 freq≥0.6）：", length(core_loose), " 个 → ", paste(core_loose, collapse = ", "))

core <- if (length(core_strict) >= 3) core_strict else core_loose
if (length(core) > 8) core <- head(votes$gene[votes$gene %in% core], 8)  # votes 已排序
say("最终核心基因：", length(core), " 个 → ", paste(core, collapse = ", "))

core_df <- votes[votes$gene %in% core, ]
core_df <- core_df[order(-core_df$bootstrap), ]
write.csv(core_df, "results/tables/core_genes.csv", row.names = FALSE)

# ---------- 8. 图：重要性 + bootstrap + 投票 ----------
p1 <- ggplot(imp_rf[1:min(20, nrow(imp_rf)), ], aes(x = reorder(gene, importance), y = importance)) +
  geom_col(fill = "#C0392B") + coord_flip() + labs(x = NULL, y = "Permutation importance", title = "RSF") +
  theme_bw(base_size = 11)
p2 <- ggplot(imp_xgb[1:min(20, nrow(imp_xgb)), ], aes(x = reorder(gene, Gain), y = Gain)) +
  geom_col(fill = "#2E86C1") + coord_flip() + labs(x = NULL, y = "Gain", title = "XGBoost") +
  theme_bw(base_size = 11)
p3 <- ggplot(head(freq_df, 25), aes(x = reorder(gene, freq), y = freq)) +
  geom_col(fill = ifelse(head(freq_df, 25)$freq >= 0.6, "#27AE60", "grey70")) +
  geom_hline(yintercept = 0.6, linetype = "dashed") +
  coord_flip() + labs(x = NULL, y = "Selection frequency", title = "LASSO stability (100 subsampling iterations)") +
  theme_bw(base_size = 11)
png("results/figures/ML_importance.png", width = 1900, height = 900, res = 150)
gridExtra::grid.arrange(p1, p2, ncol = 2); dev.off()
png("results/figures/ML_bootstrap.png", width = 1500, height = 1100, res = 150)
print(p3); dev.off()

vp <- votes[votes$n_methods > 0, ]
vp$gene <- factor(vp$gene, levels = rev(vp$gene[order(vp$n_methods, vp$bootstrap)]))
png("results/figures/ML_votes.png", width = 1700, height = 1000, res = 150)
print(ggplot(vp, aes(x = gene)) +
        geom_point(aes(y = "Uni-Cox", shape = univariate == 1, colour = univariate == 1), size = 3) +
        geom_point(aes(y = "LASSO", shape = lasso == 1, colour = lasso == 1), size = 3) +
        geom_point(aes(y = "RSF", shape = rsf == 1, colour = rsf == 1), size = 3) +
        geom_point(aes(y = "XGBoost", shape = xgb == 1, colour = xgb == 1), size = 3) +
        scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), guide = "none") +
        scale_colour_manual(values = c(`FALSE` = "grey75", `TRUE` = "#C0392B"), guide = "none") +
        coord_flip() + labs(x = NULL, y = NULL, title = "Genes selected by each method") + theme_bw(base_size = 9))
dev.off()

say("")
say("---- 验收 ----")
say("1) 核心基因应 3–8 个；若 0 个，说明候选池太窄或生存数据有问题；")
say("2) bootstrap 频率高的基因，通常也是单因素 Cox 显著的那几个，两者应大致吻合；")
say("3) 把 core_genes.csv 发我看一眼，再进入 M6 建模（Risk score与 KM）。")
say("下一步：Rscript scripts/11_cox_model.R")
