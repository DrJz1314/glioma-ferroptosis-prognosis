# ============================================================
# 43b_nested_cv_10fold.R
# 用途：回应审稿人：嵌套 CV 只用了 5 折 × 10 次。增加 10 折 × 10 次重复敏感性分析。
# 与 36_audit_nested_cv.R 相同筛选流程：单因素 Cox P<0.05 → 10 折 LASSO(lambda.min) → Cox。
# 产出：results/tables/audit_nested_cv_10fold_folds.csv / _summary.csv
# ============================================================
suppressPackageStartupMessages({ library(survival); library(glmnet); library(data.table) })
set.seed(2026)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(paste0(...), "\n")
expr <- readRDS("data/processed/TCGA_expr.rds")
cli <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
cand <- read.csv("results/tables/candidate_genes.csv", stringsAsFactors = FALSE)
genes <- intersect(cand$symbol, rownames(expr))
x_all <- t(expr[genes, cli$sample, drop = FALSE]); colnames(x_all) <- genes
dat <- data.frame(x_all, OS_mon = cli$OS / 30.44, status = cli$status, check.names = FALSE)
cindex_of <- function(time, status, lp) as.numeric(summary(coxph(Surv(time, status) ~ lp, data = data.frame(time=time,status=status,lp=lp)))$concordance[1])
n_rep <- 10; k <- 10
out <- list()
for (r in 1:n_rep) {
  set.seed(20260 + r)
  folds <- sample(rep(1:k, length.out = nrow(dat)))
  for (f in 1:k) {
    tr <- which(folds != f); te <- which(folds == f)
    dtr <- dat[tr, ]; dte <- dat[te, ]
    pv <- sapply(genes, function(g) {
      fit <- try(coxph(Surv(OS_mon, status) ~ dtr[[g]], data = dtr), silent = TRUE)
      if (inherits(fit, "try-error")) return(NA)
      summary(fit)$coefficients[5]
    })
    keep <- names(pv)[!is.na(pv) & pv < 0.05]
    if (length(keep) < 3) keep <- names(sort(pv))[1:min(10, length(pv))]
    Xtr <- as.matrix(dtr[, keep, drop = FALSE]); ytr <- Surv(dtr$OS_mon, dtr$status)
    cvs <- try(cv.glmnet(Xtr, ytr, family = "cox", alpha = 1, nfolds = 10), silent = TRUE)
    if (inherits(cvs, "try-error")) next
    cf <- as.matrix(coef(cvs, s = "lambda.min")); selt <- rownames(cf)[cf[, 1] != 0]
    if (length(selt) < 2) selt <- head(rownames(cf)[order(-abs(cf[, 1]))], 2)
    fit <- try(coxph(Surv(OS_mon, status) ~ ., data = dtr[, c(selt, "OS_mon", "status"), drop = FALSE]), silent = TRUE)
    if (inherits(fit, "try-error")) next
    lp_te <- try(predict(fit, newdata = dte[, selt, drop = FALSE], type = "lp"), silent = TRUE)
    if (inherits(lp_te, "try-error")) next
    ci <- try(cindex_of(dte$OS_mon, dte$status, lp_te), silent = TRUE)
    if (inherits(ci, "try-error")) next
    out[[length(out) + 1]] <- data.table(repeat_id = r, fold = f, n_train = length(tr), n_test = length(te), n_selected = length(selt), C_index = ci, genes = paste(selt, collapse = ";"))
  }
  say("完成第 ", r, " 次重复")
}
res <- rbindlist(out)
fwrite(res, "results/tables/audit_nested_cv_10fold_folds.csv")
sm <- res[, .(n_folds = .N, mean_C = mean(C_index), median_C = median(C_index), sd_C = sd(C_index), q25 = quantile(C_index, .25), q75 = quantile(C_index, .75))]
fwrite(sm, "results/tables/audit_nested_cv_10fold_summary.csv")
print(sm)
