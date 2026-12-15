# ============================================================
# 11c_cgga_molecular.R
# 用途：CGGA 两个外部队列中，IDH 突变、1p19q 缺失、MGMT 启动子甲基化
#       与风险评分的关系；校正分子标志物后的独立预后价值；分子亚组分层分析
# 输入：data/processed/val_CGGA325.rds、val_CGGA693.rds、results/model/cox_model.rds
# 产物：results/tables/cgga_molecular_association.csv
#       results/tables/cgga_molecular_cox.csv
#       results/tables/cgga_molecular_subgroups.csv
#       results/figures/Cgga_risk_by_marker.png、Cgga_molecular_forest.png
# 对应：纯生信补齐第 1 步（P0）
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(survminer); library(ggplot2); library(dplyr)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

m <- readRDS("results/model/cox_model.rds")
say("模型基因：", paste(m$genes, collapse = ", "), " | 训练 C-index ", round(m$cindex, 3))

cohorts <- list(
  CGGA325 = list(file = "data/processed/val_CGGA325.rds", label = "CGGA_325"),
  CGGA693 = list(file = "data/processed/val_CGGA693.rds", label = "CGGA_693")
)

clean_marker <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "na", "N/A", "not available", "unknown", "Unknown")] <- NA
  x
}

dat <- list()
for (nm in names(cohorts)) {
  x <- readRDS(cohorts[[nm]]$file)
  e <- x$expr; cl <- x$clin
  g <- intersect(m$genes, rownames(e))
  say("== ", nm, "：", ncol(e), " 例，命中基因 ", length(g), "/", length(m$genes),
      "（缺：", paste(setdiff(m$genes, g), collapse = ", "), "）")
  z <- t(scale(t(e[g, , drop = FALSE])))
  beta <- m$beta[match(g, m$genes)]
  risk <- as.numeric(colSums(beta * z, na.rm = TRUE))

  d <- data.frame(
    cohort = cohorts[[nm]]$label,
    sample = colnames(e),
    OS_mon = cl$OS_mon,
    status = cl$status,
    risk = risk,
    grade = clean_marker(cl$Grade),
    age = cl$Age,
    idh = clean_marker(cl$IDH_mutation_status),
    codel = clean_marker(cl[["1p19q_codeletion_status"]]),
    mgmt = clean_marker(cl$MGMTp_methylation_status),
    stringsAsFactors = FALSE
  )
  d <- d[is.finite(d$OS_mon) & !is.na(d$status) & is.finite(d$risk) & d$OS_mon > 0, ]
  d$group <- factor(ifelse(d$risk > median(d$risk), "High", "Low"), levels = c("Low", "High"))
  d$risk_z <- as.numeric(scale(d$risk))
  d$age10 <- d$age / 10
  d$grade <- factor(sub("WHO ", "", d$grade), levels = c("II", "III", "IV"))
  d$idh <- factor(d$idh, levels = c("Wildtype", "Mutant"))
  d$codel <- factor(d$codel, levels = c("Non-codel", "Codel"))
  d$mgmt <- factor(d$mgmt, levels = c("un-methylated", "methylated"))
  say("   可用样本 n=", nrow(d), "，事件 ", sum(d$status),
      "；IDH 可用 ", sum(!is.na(d$idh)), "，1p19q 可用 ", sum(!is.na(d$codel)),
      "，MGMT 可用 ", sum(!is.na(d$mgmt)))
  dat[[nm]] <- d
}
pool <- do.call(rbind, dat)
pool$cohort <- factor(pool$cohort)

# ---------- 1. 风险评分与分子标志物的关联 ----------
assoc <- list()
for (cn in c(names(dat), "Pooled")) {
  d <- if (cn == "Pooled") pool else dat[[cn]]
  for (mk in c("idh", "codel", "mgmt")) {
    ok <- !is.na(d[[mk]]) & is.finite(d$risk)
    dd <- d[ok, ]
    tt <- wilcox.test(dd$risk ~ dd[[mk]], exact = FALSE)
    med <- tapply(dd$risk, dd[[mk]], median)
    tab <- table(dd$group, dd[[mk]])
    fp <- tryCatch(fisher.test(tab)$p.value, error = function(e) NA_real_)
    assoc[[length(assoc) + 1]] <- data.frame(
      cohort = cn, marker = mk,
      level1 = levels(dd[[mk]])[1], n1 = sum(dd[[mk]] == levels(dd[[mk]])[1]),
      median1 = med[1],
      level2 = levels(dd[[mk]])[2], n2 = sum(dd[[mk]] == levels(dd[[mk]])[2]),
      median2 = med[2],
      wilcox_risk_P = tt$p.value,
      fisher_highlow_P = fp,
      stringsAsFactors = FALSE
    )
    say(sprintf("%s %s：%s(n=%d,中位%.3f) vs %s(n=%d,中位%.3f), risk Wilcoxon P=%.2g; 高低风险组×标志物 Fisher P=%.2g",
                cn, mk, levels(dd[[mk]])[1], sum(dd[[mk]] == levels(dd[[mk]])[1]), med[1],
                levels(dd[[mk]])[2], sum(dd[[mk]] == levels(dd[[mk]])[2]), med[2],
                tt$p.value, fp))
  }
  # grade（三组）Kruskal
  ok <- !is.na(d$grade) & is.finite(d$risk)
  kt <- kruskal.test(d$risk[ok] ~ d$grade[ok])
  medg <- tapply(d$risk[ok], d$grade[ok], median)
  assoc[[length(assoc) + 1]] <- data.frame(
    cohort = cn, marker = "grade",
    level1 = "II", n1 = sum(d$grade[ok] == "II"), median1 = medg["II"],
    level2 = "III/IV", n2 = sum(d$grade[ok] %in% c("III", "IV")),
    median2 = mean(medg[c("III", "IV")]),
    wilcox_risk_P = kt$p.value,
    fisher_highlow_P = NA_real_,
    stringsAsFactors = FALSE
  )
  say(sprintf("%s grade：II(n=%d,中位%.3f) / III(%.3f,n=%d) / IV(%.3f,n=%d), Kruskal P=%.2g",
              cn, sum(d$grade[ok] == "II"), medg["II"], medg["III"], sum(d$grade[ok] == "III"),
              medg["IV"], sum(d$grade[ok] == "IV"), kt$p.value))
}
assoc <- do.call(rbind, assoc)
write.csv(assoc, "results/tables/cgga_molecular_association.csv", row.names = FALSE)

# ---------- 2. 多因素 Cox：逐步加入分子标志物 ----------
fit_cox <- function(formula, data, label) {
  f <- coxph(formula, data = data)
  s <- summary(f)
  ci <- s$conf.int
  # 提取风险分组行（groupHigh）
  rn <- grep("^groupHigh", rownames(ci), value = TRUE)
  if (length(rn) == 0) return(NULL)
  data.frame(model = label, n = f$n, events = f$nevent,
             HR = ci[rn, "exp(coef)"], lower = ci[rn, "lower .95"], upper = ci[rn, "upper .95"],
             P = s$coefficients[rn, "Pr(>|z|)"],
             Cindex = as.numeric(s$concordance[1]),
             stringsAsFactors = FALSE)
}

cox_res <- list()
for (cn in c(names(dat), "Pooled")) {
  d <- if (cn == "Pooled") pool else dat[[cn]]
  base <- "Surv(OS_mon, status) ~ "
  models <- list(
    "univariable_group"  = reformulate(c("group"), response = "Surv(OS_mon, status)"),
    "age_grade"          = if (cn == "Pooled") reformulate(c("group","age10","grade","cohort"), response = "Surv(OS_mon, status)") else reformulate(c("group","age10","grade"), response = "Surv(OS_mon, status)"),
    "plus_IDH"           = if (cn == "Pooled") reformulate(c("group","age10","grade","idh","cohort"), response = "Surv(OS_mon, status)") else reformulate(c("group","age10","grade","idh"), response = "Surv(OS_mon, status)"),
    "plus_1p19q"         = if (cn == "Pooled") reformulate(c("group","age10","grade","idh","codel","cohort"), response = "Surv(OS_mon, status)") else reformulate(c("group","age10","grade","idh","codel"), response = "Surv(OS_mon, status)"),
    "plus_MGMT"          = if (cn == "Pooled") reformulate(c("group","age10","grade","idh","codel","mgmt","cohort"), response = "Surv(OS_mon, status)") else reformulate(c("group","age10","grade","idh","codel","mgmt"), response = "Surv(OS_mon, status)")
  )
  for (mn in names(models)) {
    d2 <- d[complete.cases(d[, c("OS_mon","status","risk","group","age10","grade","idh","codel","mgmt")]), ]
    if (cn == "Pooled") d2 <- d[complete.cases(d[, c("OS_mon","status","risk","group","age10","grade","idh","codel","mgmt","cohort")]), ]
    if (nrow(d2) < 50 || sum(d2$status) < 20) next
    r <- tryCatch(fit_cox(models[[mn]], d2, mn), error = function(e) { say("模型失败 ", cn, " ", mn, ": ", conditionMessage(e)); NULL })
    if (!is.null(r)) { r$cohort <- cn; cox_res[[length(cox_res) + 1]] <- r
      say(sprintf("%s %-18s n=%d 事件=%d | risk HR=%.2f (%.2f–%.2f) P=%.2g | C=%.3f",
                  cn, mn, r$n, r$events, r$HR, r$lower, r$upper, r$P, r$Cindex)) }
  }
}
cox_res <- do.call(rbind, cox_res)
write.csv(cox_res, "results/tables/cgga_molecular_cox.csv", row.names = FALSE)

# ---------- 3. 分子亚组分层分析（组内中位数分组）+ 交互检验 ----------
sub_rows <- list()
for (cn in c(names(dat), "Pooled")) {
  d <- if (cn == "Pooled") pool else dat[[cn]]
  for (mk in c("idh", "codel", "mgmt")) {
    for (lv in levels(d[[mk]])) {
      dd <- d[!is.na(d[[mk]]) & d[[mk]] == lv, ]
      dd$grp <- factor(ifelse(dd$risk > median(dd$risk), "High", "Low"), levels = c("Low", "High"))
      f <- survfit(Surv(OS_mon, status) ~ grp, data = dd)
      lr <- survdiff(Surv(OS_mon, status) ~ grp, data = dd)
      p_lr <- 1 - pchisq(lr$chisq, df = 1)
      cx <- coxph(Surv(OS_mon, status) ~ grp, data = dd)
      s <- summary(cx)
      ci <- s$conf.int
      df_res <- df.residual(cx)
      cidx <- as.numeric(summary(coxph(Surv(OS_mon, status) ~ risk, data = dd))$concordance[1])
      sub_rows[[length(sub_rows) + 1]] <- data.frame(
        cohort = cn, marker = mk, level = lv,
        n = nrow(dd), events = sum(dd$status),
        HR = ci["grpHigh", "exp(coef)"], lower = ci["grpHigh", "lower .95"], upper = ci["grpHigh", "upper .95"],
        P_cox = s$coefficients["grpHigh", "Pr(>|z|)"], P_logrank = p_lr,
        Cindex_cont = cidx, stringsAsFactors = FALSE
      )
      say(sprintf("%s %s=%s：n=%d 事件=%d HR=%.2f (%.2f–%.2f) log-rank P=%.2g C=%.3f",
                  cn, mk, lv, nrow(dd), sum(dd$status), ci["grpHigh","exp(coef)"],
                  ci["grpHigh","lower .95"], ci["grpHigh","upper .95"], p_lr, cidx))
    }
    # 交互检验
    dd <- d[!is.na(d[[mk]]), ]
    dd$grp <- factor(ifelse(dd$risk > median(dd$risk), "High", "Low"), levels = c("Low", "High"))
    ix <- tryCatch(anova(coxph(Surv(OS_mon, status) ~ grp + dd[[mk]], data = dd),
                         coxph(Surv(OS_mon, status) ~ grp * dd[[mk]], data = dd)), error = function(e) NULL)
    p_int <- if (!is.null(ix)) ix$`Pr(>|Chi|)`[2] else NA_real_
    sub_rows[[length(sub_rows) + 1]] <- data.frame(
      cohort = cn, marker = mk, level = "INTERACTION",
      n = nrow(dd), events = sum(dd$status),
      HR = NA, lower = NA, upper = NA, P_cox = p_int, P_logrank = NA, Cindex_cont = NA,
      stringsAsFactors = FALSE
    )
    say(sprintf("%s %s 交互 P=%.3g", cn, mk, p_int))
  }
}
sub_res <- do.call(rbind, sub_rows)
write.csv(sub_res, "results/tables/cgga_molecular_subgroups.csv", row.names = FALSE)

# ---------- 4. 图 ----------
pd <- do.call(rbind, lapply(dat, function(x) x))
pd <- pd[!is.na(pd$idh) | !is.na(pd$codel) | !is.na(pd$mgmt), ]
long <- do.call(rbind, lapply(c("idh", "codel", "mgmt"), function(mk) {
  data.frame(cohort = pd$cohort, risk = pd$risk, group = pd$group,
             marker = c(idh = "IDH", codel = "1p/19q", mgmt = "MGMT")[mk],
             level = as.character(pd[[mk]]))
}))
long <- long[!is.na(long$level), ]
long$marker <- factor(long$marker, levels = c("IDH", "1p/19q", "MGMT"))
long$level <- factor(gsub("-", "-", long$level),
                     levels = c("Wildtype","Mutant","Non-codel","Codel","un-methylated","methylated"))
pl <- lapply(split(long, long$marker), function(dd) {
  p <- wilcox.test(dd$risk ~ dd$level)$p.value
  ggplot(dd, aes(x = level, y = risk, fill = level)) +
    geom_boxplot(outlier.size = 0.5, width = 0.6) +
    scale_fill_manual(values = c("#2E86C1", "#C0392B", "#7F8C8D", "#8E44AD", "#16A085", "#E67E22")) +
    labs(title = as.character(dd$marker[1]), x = NULL, y = "Risk score",
         subtitle = paste0("Wilcoxon P = ", format.pval(p, digits = 2, eps = 1e-16))) +
    theme_bw(base_size = 10) + theme(legend.position = "none",
      axis.text.x = element_text(angle = 25, hjust = 1))
})

png("results/figures/Cgga_risk_by_marker.png", width = 2400, height = 900, res = 200)
gridExtra::grid.arrange(grobs = pl, ncol = 3)
dev.off()

forest_plot <- function(df, title, out, xlab = "HR (95% CI)") {
  df$label <- factor(df$label, levels = rev(unique(df$label)))
  p <- ggplot(df, aes(x = HR, y = label)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2, color = "#C0392B") +
    geom_point(color = "#C0392B", size = 2) +
    geom_text(aes(x = upper, label = sprintf("%.2f (%.2f–%.2f), P=%.2g", HR, lower, upper, Pval)),
              hjust = -0.08, size = 2.8) +
    scale_x_log10() + coord_cartesian(clip = "off") +
    labs(x = xlab, y = NULL, title = title) +
    theme_bw(base_size = 10) + theme(plot.margin = margin(6, 150, 6, 6))
  ggsave(out, p, width = 9.5, height = max(3, 0.4 * nrow(df) + 1.5), dpi = 200)
}

# 多因素模型森林图（两个队列）
fx <- cox_res[cox_res$cohort %in% names(dat) & cox_res$model != "univariable_group", ]
fx$label <- paste(fx$cohort, fx$model)
fx$Pval <- fx$P
forest_plot(fx, "Risk group (High vs Low) after adjustment for molecular markers",
            "results/figures/Cgga_molecular_forest.png")

# 亚组森林图（673? 合并队列）
fs <- sub_res[sub_res$cohort == "Pooled" & sub_res$level != "INTERACTION", ]
fs$label <- paste0(toupper(fs$marker), " ", fs$level)
fs$Pval <- fs$P_cox
forest_plot(fs, "Subgroup analysis by molecular markers (CGGA pooled, within-stratum median split)",
            "results/figures/Cgga_subgroup_forest.png")

say("")
say("---- 输出 ----")
say("results/tables/cgga_molecular_association.csv")
say("results/tables/cgga_molecular_cox.csv")
say("results/tables/cgga_molecular_subgroups.csv")
say("results/figures/Cgga_risk_by_marker.png / Cgga_molecular_forest.png / Cgga_subgroup_forest.png")
