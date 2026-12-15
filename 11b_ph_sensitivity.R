# ============================================================
# 11b_ph_sensitivity.R
# 用途：比例风险（PH）假设不满足时的敏感性分析（方案补充）
# 产出：results/tables/ph_sensitivity.csv、results/logs/ph_sensitivity.log、
#       results/figures/PH_sensitivity.png
# 内容：① cox.zph 逐变量/全局 ② 分段 HR（0-24 / 24-60 / >60 月）
#       ③ 时间依赖系数 Cox（HR 随 log(time) 变化） ④ RMST 差（12/24/36/60 月，bootstrap CI）
#       ⑤ 12/24 月 landmark 分析 ⑥ 按 WHO 分级分层的 Cox
# 说明：铁律不变——系数、标准化参数、切点全部来自冻结模型，这里只做评估，不重新拟合模型
# ============================================================
suppressPackageStartupMessages({
  library(survival); library(ggplot2); library(patchwork)
})
say <- function(...) cat(paste0(...), "\n")
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)

expr <- readRDS("data/processed/TCGA_expr.rds")
cli  <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
m    <- readRDS("results/model/cox_model.rds")

cli$OS_mon <- cli$OS / 30.44
cli$risk <- 0
for (k in seq_along(m$genes)) {
  gname <- m$genes[k]
  cli$risk <- cli$risk + (as.numeric(expr[gname, cli$sample]) - m$mu[gname]) / m$sds[gname] * m$beta[k]
}
cli$group <- factor(ifelse(cli$risk > m$cut_off, "High", "Low"), levels = c("Low", "High"))
cli$risk_z <- as.numeric(scale(cli$risk))
cli$age10 <- cli$age / 10
cli$sex_male <- as.integer(toupper(cli$sex) == "MALE")
cli$grade <- factor(cli$grade, levels = c("II", "III", "IV"))
d <- cli[!is.na(cli$OS_mon) & cli$OS_mon > 0 & !is.na(cli$status), ]
d$gradeIII <- as.integer(d$grade == "III")
d$gradeIV  <- as.integer(d$grade == "IV")
say("样本 n = ", nrow(d), "；事件 = ", sum(d$status))

out <- list()
add <- function(section, item, n, events, est, lo, hi, P) {
  out[[length(out) + 1]] <<- data.frame(section = section, item = item, n = n, events = events,
                                        estimate = est, lower = lo, upper = hi, P = P)
}

# ---------- 1. cox.zph ----------
zph_uni <- cox.zph(coxph(Surv(OS_mon, status) ~ risk_z, data = d))
say("\n== cox.zph（risk_z 单因素）==")
print(zph_uni$table)
add("Schoenfeld", "risk_z (univariate)", nrow(d), sum(d$status),
    zph_uni$table["risk_z", "chisq"], NA, NA, zph_uni$table["risk_z", "p"])
add("Schoenfeld", "GLOBAL (univariate)", nrow(d), sum(d$status),
    zph_uni$table["GLOBAL", "chisq"], NA, NA, zph_uni$table["GLOBAL", "p"])

d_mv <- d[!is.na(d$grade), ]
say("多因素完整病例 n = ", nrow(d_mv), "；事件 = ", sum(d_mv$status))
zph_mul <- cox.zph(coxph(Surv(OS_mon, status) ~ group + age10 + sex_male + grade, data = d_mv))
say("\n== cox.zph（多因素：group+age10+sex+grade）==")
print(zph_mul$table)
for (rn in rownames(zph_mul$table)) {
  add("Schoenfeld_multivar", rn, nrow(d_mv), sum(d_mv$status),
      zph_mul$table[rn, "chisq"], NA, NA, zph_mul$table[rn, "p"])
}

for (g in m$genes) d[[paste0("z_", g)]] <- (as.numeric(expr[g, d$sample]) - m$mu[g]) / m$sds[g]
fit_gene <- coxph(as.formula(paste("Surv(OS_mon, status) ~", paste(paste0("z_", m$genes), collapse = " + "))), data = d)
zph_gene <- cox.zph(fit_gene)
say("\n== cox.zph（6 基因 Cox 模型）==")
print(zph_gene$table)
for (rn in rownames(zph_gene$table)) {
  add("Schoenfeld_6gene", rn, m$n_train, m$events,
      zph_gene$table[rn, "chisq"], NA, NA, zph_gene$table[rn, "p"])
}

# ---------- 2. 分段 HR（0-24 / 24-60 / >60 月） ----------
sp <- survSplit(Surv(OS_mon, status) ~ ., data = d, cut = c(24, 60), episode = "period")
sp$period <- factor(sp$period, levels = 1:3, labels = c("0-24m", "24-60m", ">60m"))
say("\n== 分段 Cox（每段独立基线；risk_z 每 SD 的 HR）==")
for (p in levels(sp$period)) {
  sub <- sp[sp$period == p, ]
  fitp <- coxph(Surv(tstart, OS_mon, status) ~ risk_z, data = sub)
  s <- summary(fitp)
  say(sprintf("%s: n=%d, events=%d, HR/SD=%.3f (%.3f-%.3f), P=%.3g", p, nrow(sub), sum(sub$status),
              s$conf.int[1, 1], s$conf.int[1, 3], s$conf.int[1, 4], s$coefficients[1, 5]))
  add("Piecewise_HR", paste0(p, " (risk_z)"), nrow(sub), sum(sub$status),
      s$conf.int[1, 1], s$conf.int[1, 3], s$conf.int[1, 4], s$coefficients[1, 5])
  fitg <- coxph(Surv(tstart, OS_mon, status) ~ group, data = sub)
  sg <- summary(fitg)
  add("Piecewise_HR", paste0(p, " (High vs Low)"), nrow(sub), sum(sub$status),
      sg$conf.int[1, 1], sg$conf.int[1, 3], sg$conf.int[1, 4], sg$coefficients[1, 5])
}

# ---------- 3. 时间依赖系数 Cox：HR(t) = exp(beta + gamma*log(t+1)) ----------
fit_tv <- coxph(Surv(OS_mon, status) ~ risk_z + tt(risk_z), data = d,
                tt = function(x, t, ...) x * log(t + 1))
say("\n== 时间依赖系数 Cox（risk_z + risk_z*log(t+1)）==")
print(summary(fit_tv)$coefficients)
b <- coef(fit_tv); V <- vcov(fit_tv)
for (tt in c(12, 36, 60)) {
  lhr <- b[1] + b[2] * log(tt + 1)
  se <- sqrt(V[1, 1] + (log(tt + 1))^2 * V[2, 2] + 2 * log(tt + 1) * V[1, 2])
  hr <- exp(lhr); lo <- exp(lhr - 1.96 * se); hi <- exp(lhr + 1.96 * se)
  pv <- 2 * pnorm(-abs(lhr / se))
  say(sprintf("HR(t=%d m)=%.3f (%.3f-%.3f), P=%.3g", tt, hr, lo, hi, pv))
  add("Time_dependent_HR", paste0("t=", tt, "m (risk_z)"), nrow(d), sum(d$status), hr, lo, hi, pv)
}
say("（时间依赖系数模型无法再做 cox.zph；其合理性由 tt 项的显著性与 HR(t) 的衰减趋势判断）")

# ---------- 4. RMST 差（bootstrap 95% CI） ----------
rmst_km <- function(time, status, tau) {
  fit <- survfit(Surv(time, status) ~ 1)
  t_all <- c(0, fit$time); s_all <- c(1, fit$surv)
  area <- 0
  for (i in seq_len(length(t_all) - 1)) {
    a <- t_all[i]; b <- t_all[i + 1]
    if (a >= tau) break
    b <- min(b, tau)
    if (b > a) area <- area + s_all[i] * (b - a)
  }
  if (max(t_all) < tau) area <- area + s_all[length(s_all)] * (tau - max(t_all))
  area
}
set.seed(2026)
B <- 2000
taus <- c(12, 24, 36, 60)
hi <- d[d$group == "High", ]; lo <- d[d$group == "Low", ]
say("\n== RMST 差（High - Low，月；bootstrap 2000 次）==")
for (tau in taus) {
  r_hi <- rmst_km(hi$OS_mon, hi$status, tau)
  r_lo <- rmst_km(lo$OS_mon, lo$status, tau)
  diff0 <- r_hi - r_lo
  bd <- replicate(B, {
    ih <- sample(nrow(hi), replace = TRUE); il <- sample(nrow(lo), replace = TRUE)
    rmst_km(hi$OS_mon[ih], hi$status[ih], tau) - rmst_km(lo$OS_mon[il], lo$status[il], tau)
  })
  ci <- quantile(bd, c(0.025, 0.975), na.rm = TRUE)
  # 双尾 bootstrap P（0 两侧）
  pboot <- 2 * min(mean(bd >= 0), mean(bd <= 0))
  say(sprintf("tau=%d m: RMST High=%.2f, Low=%.2f, diff=%.2f (%.2f to %.2f), P_boot=%.3g",
              tau, r_hi, r_lo, diff0, ci[1], ci[2], pboot))
  add("RMST_diff", paste0("tau=", tau, "m (High-Low, months)"), nrow(d), sum(d$status),
      diff0, as.numeric(ci[1]), as.numeric(ci[2]), pboot)
}

# ---------- 5. Landmark 分析（12 / 24 月） ----------
say("\n== Landmark 分析（多因素：group+age10+sex+grade）==")
for (lm in c(12, 24)) {
  s1 <- d[d$OS_mon > lm, ]
  s1$OS_lm <- s1$OS_mon - lm
  s1 <- s1[!is.na(s1$grade), ]
  f <- coxph(Surv(OS_lm, status) ~ group + age10 + sex_male + grade, data = s1)
  s <- summary(f)
  i <- grep("group", rownames(s$coefficients))[1]
  say(sprintf("landmark=%d m: n=%d, events=%d, HR(High vs Low)=%.3f (%.3f-%.3f), P=%.3g",
              lm, nrow(s1), sum(s1$status), s$conf.int[i, 1], s$conf.int[i, 3], s$conf.int[i, 4], s$coefficients[i, 5]))
  add("Landmark", paste0("landmark ", lm, "m (High vs Low, adjusted)"), nrow(s1), sum(s1$status),
      s$conf.int[i, 1], s$conf.int[i, 3], s$conf.int[i, 4], s$coefficients[i, 5])
}

# ---------- 6. 分级分层 Cox + 交互检验 ----------
fit_strat <- coxph(Surv(OS_mon, status) ~ group + strata(grade), data = d_mv)
s <- summary(fit_strat)
say("\n== 按 WHO 分级分层的 Cox（group, strata(grade)）==")
say(sprintf("HR(High vs Low)=%.3f (%.3f-%.3f), P=%.3g", s$conf.int[1, 1], s$conf.int[1, 3], s$conf.int[1, 4], s$coefficients[1, 5]))
add("Stratified", "High vs Low (strata grade)", nrow(d_mv), sum(d_mv$status),
    s$conf.int[1, 1], s$conf.int[1, 3], s$conf.int[1, 4], s$coefficients[1, 5])

say("\n（group x grade 交互模型因 GBM 恒为 IV 级、与队列共线，会出现分离，不作正式检验；亚组 HR 见 subgroup_HR.csv）\n")

fit_strat2 <- coxph(Surv(OS_mon, status) ~ group + strata(cohort), data = d_mv)
s2 <- summary(fit_strat2)
say("\n== 按队列分层（GBM/LGG）==")
say(sprintf("HR(High vs Low)=%.3f (%.3f-%.3f), P=%.3g", s2$conf.int[1, 1], s2$conf.int[1, 3], s2$conf.int[1, 4], s2$coefficients[1, 5]))
add("Stratified", "High vs Low (strata cohort)", nrow(d_mv), sum(d_mv$status),
    s2$conf.int[1, 1], s2$conf.int[1, 3], s2$conf.int[1, 4], s2$coefficients[1, 5])

# ---------- 7. 汇总表 + 图 + 日志 ----------
res <- do.call(rbind, out)
write.csv(res, "results/tables/ph_sensitivity.csv", row.names = FALSE)

# 图：A 分段 HR（risk_z），B RMST 差
pw <- res[res$section == "Piecewise_HR" & grepl("risk_z", res$item), ]
pw$item <- factor(pw$item, levels = c("0-24m (risk_z)", "24-60m (risk_z)", ">60m (risk_z)"))
p1 <- ggplot(pw, aes(x = item, y = estimate)) +
  geom_point(size = 3, color = "#C0392B") +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "#C0392B") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  labs(x = NULL, y = "HR per SD of risk score (95% CI)", title = "A  Piecewise HR over follow-up") +
  theme_bw(base_size = 11) + coord_flip()
rm <- res[res$section == "RMST_diff", ]
rm$item <- factor(rm$item, levels = rev(rm$item))
p2 <- ggplot(rm, aes(x = item, y = estimate)) +
  geom_point(size = 3, color = "#2E86C1") +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "#2E86C1") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  labs(x = NULL, y = "RMST difference, High - Low (months)", title = "B  Restricted mean survival time difference") +
  theme_bw(base_size = 11) + coord_flip()
png("results/figures/PH_sensitivity.png", width = 1600, height = 900, res = 150)
print(p1 + p2)
dev.off()
say("\n输出：results/tables/ph_sensitivity.csv、results/figures/PH_sensitivity.png")
