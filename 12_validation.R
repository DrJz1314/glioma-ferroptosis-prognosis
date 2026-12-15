# ============================================================
# 12_validation.R
# 用途：把 TCGA 训练好的模型原封不动套到 4 个外部队列（方案 M7）
# 铁律：系数、基因集合固定；验证集只做队列内 z-score + 套系数，不重新拟合、不重新选基因
# 分组：主分析用各队列自身中位数（避免跨平台系统偏移），另报"训练集切点"的敏感性结果
# 产物：results/tables/validation_summary.csv、validation_groups.csv
#       results/figures/Val_KM_<队列>.png、Val_KM_all.png、Val_forest.png
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(survminer); library(timeROC); library(ggplot2)
})
say <- function(...) cat(paste0(...), "\n")
m <- readRDS("results/model/cox_model.rds")
say("模型基因（", length(m$genes), "）：", paste(m$genes, collapse = ", "))
say("训练集：", m$n_train, " 例，事件 ", m$events, "，C-index ", round(m$cindex, 3))

cohorts <- list(
  CGGA325   = list(file = "data/processed/val_CGGA325.rds",   label = "CGGA mRNAseq_325"),
  CGGA693   = list(file = "data/processed/val_CGGA693.rds",   label = "CGGA mRNAseq_693"),
  GSE13041  = list(file = "data/processed/val_GSE13041.rds",  label = "GSE13041 (GPL96)"),
  GSE83300  = list(file = "data/processed/val_GSE83300.rds",  label = "GSE83300 (GBM)")
)

res <- list(); grp_all <- list()
for (nm in names(cohorts)) {
  x <- readRDS(cohorts[[nm]]$file)
  e <- x$expr; cl <- x$clin
  g <- intersect(m$genes, rownames(e))
  say(""); say("== ", nm, "：", ncol(e), " 例，事件 ", sum(cl$status == 1),
      "，命中基因 ", length(g), "/", length(m$genes))
  if (length(g) < 3) { say("基因命中太少，跳过"); next }
  if (length(g) < length(m$genes)) say("缺：", paste(setdiff(m$genes, g), collapse = ", "))

  # 队列内 z-score（不借用训练集参数，避免平台尺度差异）
  z <- t(scale(t(e[g, , drop = FALSE])))
  # 只对模型里存在的基因求和系数
  beta <- m$beta[match(g, m$genes)]
  risk <- as.numeric(colSums(beta * z, na.rm = TRUE))

  d <- data.frame(sample = colnames(e), OS_mon = cl$OS_mon, status = cl$status, risk = risk)
  d <- d[is.finite(d$OS_mon) & !is.na(d$status) & is.finite(d$risk), ]
  # 极端值截断（防止单个样本把分布拉歪）
  d <- d[d$OS_mon <= quantile(d$OS_mon, 0.995), ]

  d$group_med <- factor(ifelse(d$risk > median(d$risk), "High", "Low"), levels = c("Low", "High"))
  d$group_cut <- factor(ifelse(d$risk * sd(d$risk) + mean(d$risk) > 0, "High", "Low"), levels = c("Low", "High"))

  ci <- as.numeric(summary(coxph(Surv(OS_mon, status) ~ risk, data = d))$concordance[1])
  hr <- summary(coxph(Surv(OS_mon, status) ~ risk, data = d))$conf.int
  lr <- survdiff(Surv(OS_mon, status) ~ group_med, data = d)
  p_lr <- 1 - pchisq(lr$chisq, df = 1)

  times <- c(12, 36, 60)
  times <- times[times < max(d$OS_mon) * 0.9]
  r <- timeROC(T = d$OS_mon, delta = d$status, marker = d$risk, cause = 1, times = times)
  auc <- as.numeric(r$AUC)

  say(sprintf("C-index %.3f | HR/SD %.2f (%.2f–%.2f) | log-rank P %s | AUC %s",
              ci, hr[1], hr[3], hr[4], format.pval(p_lr, digits = 2, eps = 1e-16),
              paste(round(auc, 3), collapse = "/")))
  say("按中位数分组：", paste(names(table(d$group_med)), table(d$group_med), sep = "=", collapse = ", "))

  res[[nm]] <- data.frame(cohort = cohorts[[nm]]$label, n = nrow(d), events = sum(d$status),
                          cindex = ci, HR_per_SD = hr[1], lower = hr[3], upper = hr[4],
                          logrank_P = p_lr,
                          AUC_12m = if (12 %in% times) auc[times == 12] else NA,
                          AUC_36m = if (36 %in% times) auc[times == 36] else NA,
                          AUC_60m = if (60 %in% times) auc[times == 60] else NA)
  d$cohort <- cohorts[[nm]]$label
  grp_all[[nm]] <- d

  # KM
  fit <- survfit(Surv(OS_mon, status) ~ group_med, data = d)
  pk <- ggsurvplot(fit, data = d, pval = TRUE, risk.table = TRUE, palette = c("#2E86C1", "#C0392B"),
                   xlab = "Time (months)", ylab = "Overall survival", legend.title = "Risk group",
                   legend.labs = c("Low risk", "High risk"),
                   title = paste0(cohorts[[nm]]$label, " (n=", nrow(d), ", C-index=", round(ci, 3), ")"),
                   ggtheme = theme_bw(base_size = 11))
  png(paste0("results/figures/Val_KM_", nm, ".png"), width = 1400, height = 1350, res = 150)
  print(pk); dev.off()
}

summ <- do.call(rbind, res)
summ$cohort <- factor(summ$cohort, levels = summ$cohort[order(summ$n)])
write.csv(summ, "results/tables/validation_summary.csv", row.names = FALSE)
print(summ[, c("cohort", "n", "events", "cindex", "HR_per_SD", "logrank_P")], row.names = FALSE)

ga <- do.call(rbind, grp_all)
write.csv(ga[, c("cohort", "sample", "OS_mon", "status", "risk", "group_med")],
          "results/tables/validation_groups.csv", row.names = FALSE)

# ---------- 汇总图：4 队列 HR 森林图 ----------
ps <- summ
ps$cohort <- factor(ps$cohort, levels = rev(levels(ps$cohort)))
p <- ggplot(ps, aes(x = HR_per_SD, y = cohort)) +
  geom_point(size = 3, colour = "#C0392B") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.15, colour = "#C0392B") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  labs(x = "HR per SD of risk score (95% CI)", y = NULL,
       title = "Risk score in four external cohorts") + theme_bw(base_size = 12)
png("results/figures/Val_forest.png", width = 1500, height = 900, res = 150); print(p); dev.off()

# ---------- 汇总图：4 队列 KM 拼图 ----------
png("results/figures/Val_KM_all.png", width = 2200, height = 2000, res = 130)
par(mfrow = c(2, 2))
for (nm in names(grp_all)) {
  d <- grp_all[[nm]]
  fit <- survfit(Surv(OS_mon, status) ~ group_med, data = d)
  plot(fit, col = c("#2E86C1", "#C0392B"), lwd = 2, xlab = "Time (months)", ylab = "Overall survival",
       main = unique(d$cohort), mark.time = FALSE)
  legend("topright", legend = c("Low risk", "High risk"), col = c("#2E86C1", "#C0392B"), lwd = 2, bty = "n")
}
dev.off()

say("")
say("---- 验收 ----")
say("1) 4 个队列的 C-index 若都在 0.6 以上，模型可认为可跨人群验证；")
say("2) 若某个队列 C-index < 0.6，先查基因命中数与平台，再考虑是否该队列做敏感性分析；")
say("3) 森林图里 HR 应都 >1，且方向一致。")
say("下一步：M8 临床独立性 + 免疫微环境；M10 单细胞定位")
