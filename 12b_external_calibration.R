# ============================================================
# 12b_external_calibration.R
# 用途：用训练集冻结的 Cox 模型，对 CGGA_325 / CGGA_693 做
#       外部校准曲线、O/E 比、校准斜率与 IPCW 决策曲线（DCA）
# 输入：results/model/cox_model.rds、data/processed/val_*.rds（CGGA325/693、GSE13041、GSE83300、GSE16011）
# 产物：results/tables/external_calibration_summary.csv
#       results/figures/Cal_ext_*.png / DCA_ext.png
# 说明：外部风险分沿用新 12_validation.R 口径（队列内基因 z-score + 冻结系数，缺失 HOTAIR 用五基因固定 β）；
#       基线风险 H0 直接取训练集冻结 coxph 对象 m$cox 的 basehaz(centered=TRUE)；
#       校准斜率 = 验证队列中以 lp 为唯一协变量的 Cox 系数（非 HR/SD 换算值），并给出 95% CI。
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(ggplot2); library(gridExtra)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

m <- readRDS("results/model/cox_model.rds")
# 训练集重建（用于取基线风险 H0；m$cox 的 data 环境不在当前 session）
expr_tr <- readRDS("data/processed/TCGA_expr.rds")
cli_tr  <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
cli_tr$OS_mon <- cli_tr$OS / 30.44
# 重建与原 coxph 函数环境同名的 dat（m$cox 的公式为 Surv(OS_mon, status) ~ z_*）
dat <- data.frame(OS_mon = cli_tr$OS_mon, status = cli_tr$status)
for (g in m$genes) dat[[paste0("z_", g)]] <-
  (as.numeric(expr_tr[g, cli_tr$sample]) - m$mu[g]) / m$sds[g]
dat <- dat[!is.na(dat$OS_mon) & dat$OS_mon > 0 & !is.na(dat$status), ]
bh <- basehaz(m$cox, centered = TRUE)
H0 <- function(t) approx(bh$time, bh$hazard, xout = t, method = "constant", rule = 2)$y
say("训练基线风险 H0(12/36/60) = ", paste(round(sapply(c(12, 36, 60), H0), 4), collapse = ", "))

cohorts <- list(
  CGGA325 = list(file = "data/processed/val_CGGA325.rds", label = "CGGA_325"),
  CGGA693 = list(file = "data/processed/val_CGGA693.rds", label = "CGGA_693"),
  GSE13041 = list(file = "data/processed/val_GSE13041.rds", label = "GSE13041"),
  GSE83300 = list(file = "data/processed/val_GSE83300.rds", label = "GSE83300"),
  GSE16011 = list(file = "data/processed/val_GSE16011.rds", label = "GSE16011")
)

get_data <- function(info) {
  x <- readRDS(info$file); e <- x$expr; cl <- x$clin
  if (grepl("GSE13041", info$file)) { e[e <= 0] <- NA; e <- log2(e) }
  g <- intersect(m$genes, rownames(e))
  z <- t(scale(t(e[g, , drop = FALSE])))
  beta <- m$beta[match(g, m$genes)]
  risk <- as.numeric(colSums(beta * z, na.rm = TRUE))
  d <- data.frame(sample = colnames(e), OS_mon = cl$OS_mon, status = cl$status, risk = risk)
  d <- d[is.finite(d$OS_mon) & !is.na(d$status) & is.finite(d$risk) & d$OS_mon > 0, ]
  d
}

# ---------- 1. 校准曲线 + O/E + 斜率 ----------
cal_sum <- list()
for (nm in names(cohorts)) {
  info <- cohorts[[nm]]; d <- get_data(info)
  say("== ", info$label, " n=", nrow(d), " 事件=", sum(d$status))
  # 验证队列内仅重估基线风险函数 H0（系数固定为训练集 β，lp 不变）
  bhv <- basehaz(coxph(Surv(OS_mon, status) ~ offset(risk), data = d), centered = TRUE)
  H0v <- function(t) approx(bhv$time, bhv$hazard, xout = t, method = "constant", rule = 2)$y
  panels <- list()
  for (t in c(12, 36, 60)) {
    d$pred_surv <- exp(-H0(t) * exp(d$risk))
    d$pred_surv_recal <- exp(-H0v(t) * exp(d$risk))
    q <- cut(d$pred_surv, quantile(d$pred_surv, probs = seq(0, 1, 0.2)),
             include.lowest = TRUE, labels = paste0("Q", 1:5))
    bins <- levels(q)
    bdf <- do.call(rbind, lapply(bins, function(b) {
      dd <- d[q == b, ]
      sf <- survfit(Surv(OS_mon, status) ~ 1, data = dd)
      ss <- summary(sf, times = t, extend = TRUE)
      data.frame(bin = b, n = nrow(dd), pred = mean(dd$pred_surv),
                 obs = ss$surv[1], lower = ss$lower[1], upper = ss$upper[1])
    }))
    sf_all <- survfit(Surv(OS_mon, status) ~ 1, data = d)
    obs_overall <- summary(sf_all, times = t, extend = TRUE)$surv[1]
    exp_overall <- mean(1 - d$pred_surv)
    exp_overall_recal <- mean(1 - d$pred_surv_recal)
    ofit <- coxph(Surv(OS_mon, status) ~ risk, data = d)
    slope <- coef(ofit)[1]
    slope_ci <- confint(ofit)["risk", ]
    cal_sum[[length(cal_sum) + 1]] <- data.frame(
      cohort = info$label, time_mon = t, n = nrow(d), events = sum(d$status),
      pred_event = exp_overall, obs_surv = obs_overall,
      obs_overall_event = 1 - obs_overall, OE_ratio = (1 - obs_overall) / exp_overall,
      pred_event_recal = exp_overall_recal,
      OE_ratio_recal = (1 - obs_overall) / exp_overall_recal,
      cox_coefficient_lnHR_per_SD = as.numeric(slope),
      cox_coefficient_lnHR_per_SD_lower = slope_ci[1], cox_coefficient_lnHR_per_SD_upper = slope_ci[2],
      cindex = as.numeric(summary(coxph(Surv(OS_mon, status) ~ risk, data = d))$concordance[1]),
      stringsAsFactors = FALSE
    )
    say(sprintf("  t=%2d 月：预测事件率 %.3f（重估 H0 后 %.3f） vs 观察 %.3f；O/E=%.2f（重估 %.2f）；校准斜率=%.2f",
                t, exp_overall, exp_overall_recal, 1 - obs_overall, (1 - obs_overall) / exp_overall,
                (1 - obs_overall) / exp_overall_recal, slope))
    panels[[length(panels) + 1]] <- ggplot(bdf, aes(x = pred, y = obs)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.015, color = "#2E86C1") +
      geom_point(size = 2, color = "#2E86C1") +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      labs(x = "Predicted overall survival", y = "Observed (KM)",
           title = paste0(info$label, "  ", t, "-month calibration")) +
      theme_bw(base_size = 10)
  }
  png(paste0("results/figures/Cal_ext_", nm, ".png"), width = 2700, height = 950, res = 200)
  grid.arrange(grobs = panels, ncol = 3)
  dev.off()
}
cal_sum <- do.call(rbind, cal_sum)
write.csv(cal_sum, "results/tables/external_calibration_summary.csv", row.names = FALSE)

# ---------- 2. IPCW 决策曲线（DCA，36 个月） ----------
dca_res <- list()
for (nm in names(cohorts)) {
  info <- cohorts[[nm]]; d <- get_data(info)
  t <- 36
  d$pred_risk <- 1 - exp(-H0(t) * exp(d$risk))
  ev <- d$status == 1 & d$OS_mon <= t
  sv <- d$OS_mon > t
  cens_fit <- survfit(Surv(OS_mon, 1 - status) ~ 1, data = d)
  Gfun <- function(tt) summary(cens_fit, times = tt, extend = TRUE)$surv
  w <- numeric(nrow(d))
  w[ev] <- 1 / Gfun(d$OS_mon[ev])
  w[sv] <- 1 / Gfun(t)
  d$ev <- ev; d$sv <- sv; d$w <- w
  thr <- seq(0.02, 0.85, by = 0.01)
  nb_model <- sapply(thr, function(pt) {
    I <- as.numeric(d$pred_risk >= pt)
    mean(d$w * I * (d$ev - d$sv * pt / (1 - pt)))
  })
  nb_all <- sapply(thr, function(pt) mean(d$w * (d$ev - d$sv * pt / (1 - pt))))
  dd <- data.frame(cohort = info$label, threshold = thr,
                   `Risk score model` = nb_model, `Treat all` = nb_all)
  dca_res[[nm]] <- dd
  say(sprintf("DCA %s：最大净获益 %.3f（阈值 %.2f）", info$label,
              max(nb_model), thr[which.max(nb_model)]))
}
dca_all <- do.call(rbind, dca_res)
write.csv(dca_all, "results/tables/external_DCA_36m.csv", row.names = FALSE)

dca_long <- reshape(dca_all, varying = c("Risk.score.model", "Treat.all"),
                    v.names = "nb", timevar = "strategy",
                    times = c("Risk score model", "Treat all"),
                    direction = "long")
dca_long$strategy <- factor(dca_long$strategy, levels = c("Risk score model", "Treat all"))
dca_long$cohort <- factor(dca_long$cohort, levels = c("CGGA_325", "CGGA_693", "GSE16011"))
pdca <- ggplot(dca_long, aes(x = threshold, y = nb, color = strategy)) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  facet_wrap(~cohort, scales = "free_y") +
  scale_color_manual(values = c("Risk score model" = "#C0392B", "Treat all" = "#7F8C8D")) +
  coord_cartesian(ylim = c(-0.05, 0.45)) +
  labs(x = "Threshold probability", y = "Net benefit", color = NULL, title = "36-month decision curve (IPCW)") +
  theme_bw(base_size = 11) + theme(legend.position = "top")
ggsave("results/figures/DCA_ext.png", pdca, width = 9, height = 4.2, dpi = 200)

say("")
say("---- 输出 ----")
say("results/tables/external_calibration_summary.csv")
say("results/tables/external_DCA_36m.csv")
say("results/figures/Cal_ext_CGGA325.png / Cal_ext_CGGA693.png / DCA_ext.png")
