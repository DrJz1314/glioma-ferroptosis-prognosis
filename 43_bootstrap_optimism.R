# ============================================================
# 43_bootstrap_optimism.R
# 正确口径的 bootstrap optimism（固定最终 6 基因模型）：
#   boot 样本拟合 -> 在 boot 样本算表观 C -> 在原始训练集算测试 C
#   optimism_b = C_boot_apparent - C_boot_on_original
#   corrected C = 原始表观 C - mean(optimism)
# 注：模型选择（LASSO/RF/XGB/Cox）本身的乐观度由 36_audit_nested_cv.R（5折×10次嵌套 CV, 0.848）估计。
# 产出：results/tables/bootstrap_optimism_summary.csv
# ============================================================
suppressPackageStartupMessages({ library(survival) })
say <- function(...) cat(paste0(...), "\n")
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

m <- readRDS("results/model/cox_model.rds")
expr <- readRDS("data/processed/TCGA_expr.rds")
cli <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
cli$OS_mon <- cli$OS / 30.44
genes <- m$genes
dat <- data.frame(OS_mon = cli$OS_mon, status = cli$status)
for (g in genes) dat[[g]] <- as.numeric(expr[g, cli$sample])
dat <- dat[!is.na(dat$OS_mon) & dat$OS_mon > 0 & !is.na(dat$status), ]
fml <- as.formula(paste("Surv(OS_mon, status) ~", paste(genes, collapse = " + ")))
cindex_lp <- function(lp, time, status) {
  as.numeric(summary(coxph(Surv(time, status) ~ lp))$concordance[1])
}
fit0 <- coxph(fml, data = dat)
lp0 <- predict(fit0, newdata = dat, type = "lp")
apparent <- cindex_lp(lp0, dat$OS_mon, dat$status)
say("表观 C-index（重拟合同 6 基因模型）：", round(apparent, 4), "（存档 m$cindex=", round(m$cindex,4), "）")

set.seed(2026)
B <- 1000
opt <- boot_c <- orig_c <- numeric(B)
for (b in 1:B) {
  idx <- sample(nrow(dat), replace = TRUE)
  db <- dat[idx, ]
  fb <- try(coxph(fml, data = db), silent = TRUE)
  if (inherits(fb, "try-error")) { opt[b] <- NA; next }
  lp_boot <- predict(fb, newdata = db, type = "lp")
  lp_orig <- predict(fb, newdata = dat, type = "lp")
  boot_c[b] <- cindex_lp(lp_boot, db$OS_mon, db$status)
  orig_c[b] <- cindex_lp(lp_orig, dat$OS_mon, dat$status)
  opt[b] <- boot_c[b] - orig_c[b]
}
ok <- is.finite(opt)
corrected <- apparent - mean(opt[ok], na.rm = TRUE)
res <- data.frame(
  model = "six-gene Cox model (fixed genes, coefficients re-estimated in bootstrap)",
  n_train = nrow(dat), events = sum(dat$status), B = sum(ok),
  apparent_C = apparent,
  mean_bootstrap_C = mean(boot_c[ok]),
  mean_original_C_from_bootstrap = mean(orig_c[ok]),
  optimism = mean(opt[ok]),
  optimism_corrected_C = corrected,
  corrected_CI_lower = as.numeric(quantile(apparent - opt[ok], 0.025)),
  corrected_CI_upper = as.numeric(quantile(apparent - opt[ok], 0.975))
)
write.csv(res, "results/tables/bootstrap_optimism_summary.csv", row.names = FALSE)
say("bootstrap B=", sum(ok), "；mean optimism=", round(res$optimism, 4),
    "；校正 C=", round(corrected, 4),
    "；95% CI ", round(res$corrected_CI_lower,4), "-", round(res$corrected_CI_upper,4))
