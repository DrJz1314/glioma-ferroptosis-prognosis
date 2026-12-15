# ============================================================
# 36_audit_nested_cv.R
# 目的：用嵌套交叉验证评估“41 候选 → 单因素 Cox + LASSO → Cox 模型”的
#       完整筛选流程的泛化 C-index，检查训练集 0.857（6 基因模型）是否过度乐观。
# 设计：外循环 5 折 × 10 次重复；每个外折训练集内部：
#       单因素 Cox P<0.05 筛基因 → 10 折 cv.glmnet(lambda.min) → coxph 拟合 →
#       外折测试集计算 C-index。统计各基因被选中的频率。
# ============================================================
suppressPackageStartupMessages({ library(survival); library(glmnet); library(data.table) })
set.seed(2026)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(paste0(...), "\n")

expr <- readRDS("data/processed/TCGA_expr.rds")
cli <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
cand <- read.csv("results/tables/candidate_genes.csv", stringsAsFactors = FALSE)
genes <- intersect(cand$symbol, rownames(expr))
x_all <- t(expr[genes, cli$sample, drop = FALSE])
colnames(x_all) <- genes
dat <- data.frame(x_all, OS_mon = cli$OS / 30.44, status = cli$status, check.names = FALSE)
say("样本：", nrow(dat), "；候选：", length(genes), "；事件：", sum(dat$status))

cindex_of <- function(time, status, lp) {
  d <- data.frame(time = time, status = status, lp = lp)
  as.numeric(summary(coxph(Surv(time, status) ~ lp, data = d))$concordance[1])
}

n_rep <- 10; k <- 5
out <- list(); sel_counts <- setNames(rep(0, length(genes)), genes); n_sel_runs <- 0
for (r in 1:n_rep) {
  set.seed(2026 + r)
  folds <- sample(rep(1:k, length.out = nrow(dat)))
  for (f in 1:k) {
    tr <- which(folds != f); te <- which(folds == f)
    dtr <- dat[tr, ]; dte <- dat[te, ]
    # 单因素 Cox（训练集）
    pv <- sapply(genes, function(g) {
      fit <- try(coxph(Surv(OS_mon, status) ~ dtr[[g]], data = dtr), silent = TRUE)
      if (inherits(fit, "try-error")) return(NA)
      summary(fit)$coefficients[5]
    })
    keep <- names(pv)[!is.na(pv) & pv < 0.05]
    if (length(keep) < 3) keep <- names(sort(pv))[1:min(10, length(pv))]
    # 内层 LASSO
    Xtr <- as.matrix(dtr[, keep, drop = FALSE])
    ytr <- Surv(dtr$OS_mon, dtr$status)
    cvs <- try(cv.glmnet(Xtr, ytr, family = "cox", alpha = 1, nfolds = 10), silent = TRUE)
    if (inherits(cvs, "try-error")) next
    cf <- as.matrix(coef(cvs, s = "lambda.min"))
    selt <- rownames(cf)[cf[, 1] != 0]
    if (length(selt) < 2) selt <- head(rownames(cf)[order(-abs(cf[, 1]))], 2)
    sel_counts[selt] <- sel_counts[selt] + 1
    n_sel_runs <- n_sel_runs + 1
    # 用训练集拟合 Cox
    fit <- try(coxph(Surv(OS_mon, status) ~ ., data = dtr[, c(selt, "OS_mon", "status"), drop = FALSE]), silent = TRUE)
    if (inherits(fit, "try-error")) next
    lp_te <- try(predict(fit, newdata = dte[, selt, drop = FALSE], type = "lp"), silent = TRUE)
    if (inherits(lp_te, "try-error")) next
    ci <- try(cindex_of(dte$OS_mon, dte$status, lp_te), silent = TRUE)
    if (inherits(ci, "try-error")) next
    out[[length(out) + 1]] <- data.table(repeat_id = r, fold = f, n_train = length(tr), n_test = length(te),
                                          n_selected = length(selt), C_index = ci,
                                          genes = paste(selt, collapse = ";"))
  }
  say("完成第 ", r, " 次重复")
}
res <- rbindlist(out)
fwrite(res, "results/tables/audit_nested_cv_folds.csv")
sm <- res[, .(n_folds = .N, mean_C = mean(C_index), median_C = median(C_index),
              sd_C = sd(C_index), q25 = quantile(C_index, .25), q75 = quantile(C_index, .75))]
fwrite(sm, "results/tables/audit_nested_cv_summary.csv")
say("嵌套 CV（", nrow(res), " 个外折）：均值 C-index = ", round(sm$mean_C, 3),
    "，中位数 = ", round(sm$median_C, 3), "，范围 ", round(min(res$C_index), 3), "–", round(max(res$C_index), 3))
say("表观 C-index（全训练集 6 基因模型）= 0.857；乐观度（表观 - 嵌套均值）≈ ", round(0.857 - sm$mean_C, 3))
freq <- data.table(gene = names(sel_counts), n_selected = as.integer(sel_counts),
                   freq = as.integer(sel_counts) / n_sel_runs)
freq <- freq[order(-freq)]
fwrite(freq, "results/tables/audit_nested_cv_selection_freq.csv")
print(head(freq, 15))
say("最终 6 基因在嵌套选择中的频率：")
print(freq[gene %in% c("KIF20A","TIMP1","CAPG","HOTAIR","STEAP3","GALNT14","GLS2")])

# figure
p <- ggplot2::ggplot(res, ggplot2::aes(x = factor(repeat_id), y = C_index)) +
  ggplot2::geom_boxplot(fill = "#AED6F1", outlier.size = 0.8) +
  ggplot2::geom_hline(yintercept = 0.857, linetype = 2, colour = "#C0392B") +
  ggplot2::labs(x = "Nested-CV repeat", y = "Outer-fold C-index",
                title = "Nested 5-fold CV (10 repeats) of the selection pipeline",
                subtitle = "Dashed line: apparent C-index of final 6-gene model (0.857)") +
  ggplot2::theme_bw(base_size = 11)
ggsave <- ggplot2::ggsave
ggsave("results/figures/Audit_nested_cv.png", p, width = 7, height = 4.2, dpi = 300)
