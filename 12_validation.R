# ============================================================
# 12_validation.R  (revised, response to reviewer)
# 外部验证：冻结训练集系数 + 修正后的标准化/切点方案
# 主分析（cohort-standardized, frozen coefficients + fixed training cutoff）：
#   - 每个外部队列内逐基因 z-score（避免芯片/测序平台尺度不可比）；
#   - gene set/beta 固定；6-gene 队列用训练 cut_off；缺 HOTAIR 的 5-gene 队列
#     用训练集训练好的 5-gene 中位切点（同样冻结，不随验证集变化）；
# 敏感性分析（strict training standardization）：
#   - 直接用训练集 mu/sds 标准化，不再做队列内 z-score；仅报告连续风险
#     discrimination（C-index / HR per SD），因为跨平台固定 cut-off 不可迁移。
# 产物：validation_summary.csv、validation_groups.csv、validation_normalization_sensitivity.csv
#       validation_GSE16011_LGG.csv、model_cutoffs.csv
#       Val_KM_*.png/pdf、Val_forest.png/pdf
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(survminer); library(timeROC); library(ggplot2)
})
say <- function(...) cat(paste0(...), "\n")
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

m <- readRDS("results/model/cox_model.rds")
b6 <- setNames(m$beta, m$genes)
say("模型基因（", length(m$genes), "）：", paste(m$genes, collapse = ", "))
say("训练集：", m$n_train, " 例，事件 ", m$events, "，C-index ", round(m$cindex, 3))

# ---- training-derived 5-gene cutoff (frozen; only training data used) ----
tc <- readRDS("data/processed/tcga_expr.rds")
g5 <- setdiff(m$genes, "HOTAIR")
calc_score <- function(e, beta, mu, sds, cohort_z = FALSE) {
  g <- names(beta)
  z <- as.matrix(e[g, , drop = FALSE])
  if (cohort_z) {
    z <- t(scale(t(z)))
  } else {
    z <- sweep(sweep(z, 1, mu[g], "-"), 1, sds[g], "/")
  }
  as.numeric(colSums(beta * z, na.rm = TRUE))
}
r6_train <- calc_score(tc, b6, m$mu, m$sds, cohort_z = FALSE)
r5_train <- calc_score(tc, b6[g5], m$mu, m$sds, cohort_z = FALSE)
cut6 <- m$cut_off
cut5 <- median(r5_train, na.rm = TRUE)
cutoffs <- data.frame(
  model = c("six_gene", "five_gene_without_HOTAIR"),
  genes = c(paste(m$genes, collapse = ";"), paste(g5, collapse = ";")),
  cutoff = c(cut6, cut5),
  training_scheme = c("TCGA mu/sd, fixed cut_off", "TCGA mu/sd, median of training 5-gene score"),
  stringsAsFactors = FALSE
)
write.csv(cutoffs, "results/tables/model_cutoffs.csv", row.names = FALSE)
say("six-gene cut_off = ", round(cut6, 4), "; five-gene frozen median cut_off = ", round(cut5, 4))

cohorts <- list(
  CGGA325  = list(file = "data/processed/val_CGGA325.rds", label = "CGGA mRNAseq_325"),
  CGGA693  = list(file = "data/processed/val_CGGA693.rds", label = "CGGA mRNAseq_693"),
  GSE13041 = list(file = "data/processed/val_GSE13041.rds", label = "GSE13041 (GPL96)"),
  GSE83300 = list(file = "data/processed/val_GSE83300.rds", label = "GSE83300 (GBM)"),
  GSE16011 = list(file = "data/processed/val_GSE16011.rds", label = "GSE16011 (LGG+GBM)")
)

res <- list(); grp_all <- list(); sens <- list()
for (nm in names(cohorts)) {
  x <- readRDS(cohorts[[nm]]$file)
  e <- x$expr; cl <- x$clin
  if (nm == "GSE13041") { e[e <= 0] <- NA; e <- log2(e) }  # linear scale -> log2
  g <- intersect(m$genes, rownames(e))
  say(""); say("== ", nm, "：", ncol(e), " 例，事件 ", sum(cl$status == 1),
      "，命中基因 ", length(g), "/", length(m$genes))
  if (length(g) < 3) { say("基因命中太少，跳过"); next }
  if (length(g) < length(m$genes)) say("缺：", paste(setdiff(m$genes, g), collapse = ", "))
  beta <- b6[g]

  # ---- primary: cohort-wise z-score, fixed coefficients + fixed training cutoff ----
  risk <- calc_score(e, beta, m$mu, m$sds, cohort_z = TRUE)
  cutoff <- if (length(g) == length(m$genes)) cut6 else cut5
  d <- data.frame(sample = colnames(e), OS_mon = cl$OS_mon, status = cl$status,
                  risk = risk, stringsAsFactors = FALSE)
  d <- d[is.finite(d$OS_mon) & d$OS_mon > 0 & !is.na(d$status) & is.finite(d$risk), ]
  d$group <- factor(ifelse(d$risk > cutoff, "High", "Low"), levels = c("Low", "High"))
  d$cohort <- cohorts[[nm]]$label
  d$model <- if (length(g) == length(m$genes)) "6-gene" else "5-gene"

  fit <- coxph(Surv(OS_mon, status) ~ risk, data = d)
  ci <- as.numeric(summary(fit)$concordance[1])
  hr <- summary(fit)$conf.int
  lr <- survdiff(Surv(OS_mon, status) ~ group, data = d)
  p_lr <- 1 - pchisq(lr$chisq, df = 1)
  times <- c(12, 36, 60); times <- times[times < max(d$OS_mon) * 0.9]
  r <- timeROC(T = d$OS_mon, delta = d$status, marker = d$risk, cause = 1, times = times)
  auc <- as.numeric(r$AUC)

  say(sprintf("C-index %.3f | HR/SD %.2f (%.2f–%.2f) | fixed cutoff %s | high=%.1f%% | log-rank P %s | AUC %s",
              ci, hr[1], hr[3], hr[4], paste(format(cutoff, digits=4)),
              100*mean(d$group == "High"), format.pval(p_lr, digits = 2, eps = 1e-16),
              paste(round(auc, 3), collapse = "/")))

  res[[nm]] <- data.frame(cohort = cohorts[[nm]]$label, n = nrow(d), events = sum(d$status),
                          cindex = ci, HR_per_SD = hr[1], lower = hr[3], upper = hr[4],
                          logrank_P = p_lr,
                          AUC_12m = if (12 %in% times) auc[times == 12] else NA,
                          AUC_36m = if (36 %in% times) auc[times == 36] else NA,
                          AUC_60m = if (60 %in% times) auc[times == 60] else NA,
                          genes_used = length(g), cutoff = cutoff,
                          high_fraction = mean(d$group == "High"))
  grp_all[[nm]] <- d

  # KM by fixed training cutoff (primary)
  fitk <- survfit(Surv(OS_mon, status) ~ group, data = d)
  pk <- ggsurvplot(fitk, data = d, pval = TRUE, risk.table = TRUE, palette = c("#2E86C1", "#C0392B"),
                   xlab = "Time (months)", ylab = "Overall survival", legend.title = "Risk group",
                   legend.labs = c("Low risk", "High risk"),
                   title = paste0(cohorts[[nm]]$label, " (n=", nrow(d), ", C-index=", round(ci, 3),
                                  ", ", length(g), "-gene)"),
                   ggtheme = theme_bw(base_size = 11))
  png(paste0("results/figures/Val_KM_", nm, ".png"), width = 1400, height = 1350, res = 150)
  print(pk); dev.off()

  # ---- sensitivity: strict training-set mu/sd, continuous discrimination only ----
  risk_tr <- calc_score(e, beta, m$mu, m$sds, cohort_z = FALSE)
  ds <- data.frame(OS_mon = cl$OS_mon, status = cl$status, risk = risk_tr)
  ds <- ds[is.finite(ds$OS_mon) & ds$OS_mon > 0 & !is.na(ds$status) & is.finite(ds$risk), ]
  fs <- coxph(Surv(OS_mon, status) ~ risk, data = ds)
  sens[[nm]] <- data.frame(cohort = cohorts[[nm]]$label, n = nrow(ds),
                           cindex = as.numeric(summary(fs)$concordance[1]),
                           HR_per_SD = exp(coef(fs) * sd(ds$risk)),
                           high_fraction_at_fixed_cutoff = mean(ds$risk > cutoff),
                           cutoff = cutoff, note = "strict training mu/sd; continuous only")
}

summ <- do.call(rbind, res)
# order: main text figure uses 4 original cohorts first, GSE16011 last
summ$cohort <- factor(summ$cohort, levels = summ$cohort[order(summ$n)])
write.csv(summ, "results/tables/validation_summary.csv", row.names = FALSE)
ga <- do.call(rbind, grp_all)
write.csv(ga[, c("cohort", "sample", "OS_mon", "status", "risk", "group", "model")],
          "results/tables/validation_groups.csv", row.names = FALSE)
write.csv(do.call(rbind, sens), "results/tables/validation_normalization_sensitivity.csv", row.names = FALSE)

# ---- GSE16011 LGG (grade II/III) subgroup and GBM (grade IV) ----
d16 <- grp_all$GSE16011
cl16 <- read.csv("results/tables/GSE16011_clinical_analysis.csv", stringsAsFactors = FALSE)
d16$grade <- cl16$grade[match(d16$sample, cl16$sample)]
subrows <- lapply(split(d16, d16$grade), function(z) {
  if (nrow(z) < 10 || sum(z$status) < 3) return(NULL)
  f <- coxph(Surv(OS_mon, status) ~ risk, data = z)
  data.frame(grade = unique(z$grade), n = nrow(z), events = sum(z$status),
             cindex = as.numeric(summary(f)$concordance[1]),
             HR_per_SD = exp(coef(f) * sd(z$risk)),
             lower = exp(confint(f)[1]), upper = exp(confint(f)[2]))
})
subdf <- do.call(rbind, subrows)
write.csv(subdf, "results/tables/validation_GSE16011_by_grade.csv", row.names = FALSE)
lgg <- d16[d16$grade %in% c("II", "III"), ]
f_lgg <- coxph(Surv(OS_mon, status) ~ risk, data = lgg)
lggrow <- data.frame(cohort = "GSE16011 LGG (grade II/III)", n = nrow(lgg), events = sum(lgg$status),
                     cindex = as.numeric(summary(f_lgg)$concordance[1]),
                     HR_per_SD = exp(coef(f_lgg) * sd(lgg$risk)),
                     lower = exp(confint(f_lgg)[1]), upper = exp(confint(f_lgg)[2]))
write.csv(lggrow, "results/tables/validation_GSE16011_LGG.csv", row.names = FALSE)

# ---- summary forest plot (all cohorts) ----
ps <- summ
ps$cohort <- factor(ps$cohort, levels = rev(levels(ps$cohort)))
p <- ggplot(ps, aes(x = HR_per_SD, y = cohort)) +
  geom_point(size = 3, colour = "#C0392B") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.15, colour = "#C0392B") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  labs(x = "HR per SD of risk score (95% CI)", y = NULL,
       title = "Risk score in external cohorts (frozen coefficients)") + theme_bw(base_size = 12)
png("results/figures/Val_forest.png", width = 1500, height = 1000, res = 150); print(p); dev.off()

# ---- summary KM panel (4 original + GSE16011 in a 2x3 grid) ----
png("results/figures/Val_KM_all.png", width = 2400, height = 2200, res = 130)
par(mfrow = c(2, 3))
for (nm in names(grp_all)) {
  d <- grp_all[[nm]]
  fitk <- survfit(Surv(OS_mon, status) ~ group, data = d)
  plot(fitk, col = c("#2E86C1", "#C0392B"), lwd = 2, xlab = "Time (months)", ylab = "Overall survival",
       main = unique(d$cohort), mark.time = FALSE)
  legend("topright", legend = c("Low risk", "High risk"), col = c("#2E86C1", "#C0392B"), lwd = 2, bty = "n")
}
dev.off()

say(""); say("---- 验收 ----")
say("1) 冻结系数 + 固定 cut-off（cohort-standardized）用于主分析；strict training mu/sd 仅作为连续评分敏感性分析。")
say("2) GSE16011 为 5-gene（缺 HOTAIR），LGG = grade II/III。")
say("3) 下一步：更新 Fig5/S5、正文和补充表。")
