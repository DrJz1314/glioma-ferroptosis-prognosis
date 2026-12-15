# ============================================================
# 11d_tcga_molecular.R
# 用途：TCGA 训练队列中 IDH / 1p19q 状态（cBioPortal PanCancer 2018 SUBTYPE）
#       与风险评分的关联、校正后独立预后价值、分子亚组分层
# 输入：data/processed/TCGA_expr.rds、TCGA_clinical.csv、TCGA_molecular_subtype.csv
#       results/model/cox_model.rds（训练冻结参数：mu、sds、beta、cut_off）
# 产物：results/tables/tcga_molecular_association.csv
#       results/tables/tcga_molecular_cox.csv
#       results/tables/tcga_molecular_subgroups.csv
#       results/figures/Tcga_risk_by_marker.png、Tcga_molecular_forest.png、Tcga_subgroup_forest.png
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(ggplot2); library(dplyr)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

m <- readRDS("results/model/cox_model.rds")
e <- readRDS("data/processed/TCGA_expr.rds")
cl <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
su <- read.csv("data/processed/TCGA_molecular_subtype.csv", stringsAsFactors = FALSE)

genes <- m$genes
miss <- setdiff(genes, rownames(e))
if (length(miss)) stop("TCGA 表达矩阵缺少基因：", paste(miss, collapse = ", "))
z <- sapply(genes, function(g) (e[g, ] - m$mu[g]) / m$sds[g])
risk <- as.numeric(z %*% m$beta)  # beta 无 names，按 m$genes 顺序对应

d <- data.frame(
  sample = cl$sample, patient = cl$patient, cohort = cl$cohort,
  age = as.numeric(cl$age), sex = cl$sex, grade = cl$grade,
  OS_mon = as.numeric(cl$OS) / 30.44, status = as.numeric(cl$status),
  risk = risk[match(cl$sample, colnames(e))],
  stringsAsFactors = FALSE
)
d <- d[is.finite(d$OS_mon) & !is.na(d$status) & is.finite(d$risk) & d$OS_mon > 0, ]
d$group <- factor(ifelse(d$risk > m$cut_off, "High", "Low"), levels = c("Low", "High"))
d$grade <- factor(d$grade, levels = c("II", "III", "IV"))
d$age10 <- d$age / 10

# ---- 分子亚型（TCGA PanCancer Atlas SUBTYPE -> IDH / 1p19q）----
su <- su[!duplicated(su$patient), ]
d <- merge(d, su[, c("patient", "subtype")], by = "patient", all.x = TRUE)
d$idh <- NA_character_
d$codel <- NA_character_
d$idh[grepl("IDHmut", d$subtype)] <- "Mutant"
d$idh[d$subtype %in% c("LGG_IDHwt", "GBM_IDHwt")] <- "Wildtype"
d$codel[grepl("non-codel", d$subtype)] <- "Non-codel"
d$codel[d$subtype %in% c("LGG_IDHmut-codel")] <- "Codel"
d$codel[d$subtype %in% c("LGG_IDHwt", "GBM_IDHwt")] <- "Non-codel"
d$idh <- factor(d$idh, levels = c("Wildtype", "Mutant"))
d$codel <- factor(d$codel, levels = c("Non-codel", "Codel"))
d$cohort <- factor(d$cohort, levels = c("LGG", "GBM"))

say("TCGA 样本 n=", nrow(d), "，事件 ", sum(d$status), "；风险分组 High ",
    sum(d$group == "High"), " / Low ", sum(d$group == "Low"))
say("亚型匹配：", sum(!is.na(d$subtype)), "；IDH 可用 ", sum(!is.na(d$idh)),
    "，1p19q 可用 ", sum(!is.na(d$codel)), "；亚型分布：")
print(table(d$subtype, useNA = "ifany"))

# ---------- 1. 关联 ----------
assoc <- list()
for (mk in c("idh", "codel")) {
  ok <- !is.na(d[[mk]]) & is.finite(d$risk)
  dd <- d[ok, ]
  tt <- wilcox.test(dd$risk ~ dd[[mk]], exact = FALSE)
  med <- tapply(dd$risk, dd[[mk]], median)
  n1 <- sum(dd[[mk]] == levels(dd[[mk]])[1]); n2 <- sum(dd[[mk]] == levels(dd[[mk]])[2])
  assoc[[length(assoc) + 1]] <- data.frame(
    marker = mk, level1 = levels(dd[[mk]])[1], n1 = n1, median1 = as.numeric(med[1]),
    level2 = levels(dd[[mk]])[2], n2 = n2, median2 = as.numeric(med[2]),
    wilcox_risk_P = tt$p.value
  )
}
# WHO grade（3 组）：Kruskal-Wallis，另打印各分级中位风险
ok <- !is.na(d$grade) & is.finite(d$risk); dd <- d[ok, ]
kt <- kruskal.test(dd$risk ~ dd$grade)
med_g <- tapply(dd$risk, dd$grade, median); n_g <- table(dd$grade)
assoc[[length(assoc) + 1]] <- data.frame(
  marker = "grade", level1 = "II/III/IV", n1 = nrow(dd), median1 = NA_real_,
  level2 = paste(names(med_g), round(med_g, 3), sep = ":", collapse = "; "), n2 = NA_real_,
  median2 = NA_real_, wilcox_risk_P = kt$p.value
)
write.csv(data.frame(grade = names(med_g), n = as.integer(n_g), median_risk = as.numeric(med_g)),
          "results/tables/tcga_molecular_grade_medians.csv", row.names = FALSE)
# 高低风险分组 vs 标志物（IDH / 1p19q，Fisher + 组别构成）
dist <- list()
for (mk in c("idh", "codel")) {
  ok <- !is.na(d[[mk]]) & d$group %in% c("Low", "High")
  tab <- table(d$group[ok], d[[mk]][ok])
  fp <- tryCatch(fisher.test(tab)$p.value, error = function(e) NA_real_)
  assoc[[length(assoc) + 1]] <- data.frame(
    marker = paste0(mk, "_group_test"), level1 = "Low vs High", n1 = sum(tab[1, ]),
    median1 = NA_real_, level2 = paste(colnames(tab), collapse = "/"), n2 = sum(tab[2, ]),
    median2 = NA_real_, wilcox_risk_P = fp
  )
  for (g in rownames(tab)) {
    for (lv in colnames(tab)) {
      dist[[length(dist) + 1]] <- data.frame(marker = mk, group = g, level = lv,
        n = tab[g, lv], pct = 100 * tab[g, lv] / sum(tab[g, ]), fisher_P = fp)
    }
  }
}
write.csv(do.call(rbind, dist), "results/tables/tcga_molecular_group_dist.csv", row.names = FALSE)
assoc <- do.call(rbind, assoc)
write.csv(assoc, "results/tables/tcga_molecular_association.csv", row.names = FALSE)
say("")
say("== 关联（TCGA，Wilcoxon / Fisher）==")
print(assoc)

# ---------- 2. 逐步校正 Cox ----------
cox_one <- function(form, tag) {
  f <- coxph(form, data = d)
  s <- summary(f)
  cidx <- as.numeric(s$concordance[1])
  data.frame(model = tag, term = rownames(s$coefficients), HR = s$conf.int[, 1],
             lower = s$conf.int[, 3], upper = s$conf.int[, 4],
             Pval = s$coefficients[, 5], n = f$n, events = f$nevent,
             C_index = cidx, stringsAsFactors = FALSE)
}
mods <- list(
  "仅风险分组"          = cox_one(Surv(OS_mon, status) ~ group, "仅风险分组"),
  "+年龄、分级"        = cox_one(Surv(OS_mon, status) ~ group + age10 + grade, "+年龄、分级"),
  "+IDH"               = cox_one(Surv(OS_mon, status) ~ group + age10 + grade + idh, "+IDH"),
  "+1p19q"             = cox_one(Surv(OS_mon, status) ~ group + age10 + grade + codel, "+1p19q"),
  "+IDH+1p19q"         = cox_one(Surv(OS_mon, status) ~ group + age10 + grade + idh + codel, "+IDH+1p19q")
)
cox_tab <- do.call(rbind, mods)
write.csv(cox_tab, "results/tables/tcga_molecular_cox.csv", row.names = FALSE)
say("")
say("== 逐步校正 Cox（TCGA）==")
print(cox_tab[cox_tab$term == "groupHigh", ])

# ---------- 3. 分子亚组分层（组内中位分组）----------
subgroup <- function(dd, label, marker) {
  dd$g_sub <- factor(ifelse(dd$risk > median(dd$risk), "High", "Low"), levels = c("Low", "High"))
  if (length(unique(dd$g_sub)) < 2) return(NULL)
  f <- coxph(Surv(OS_mon, status) ~ g_sub, data = dd)
  s <- summary(f)
  data.frame(strata = label, marker = marker, n = nrow(dd), events = sum(dd$status),
             HR = s$conf.int[1, 1], lower = s$conf.int[1, 3], upper = s$conf.int[1, 4],
             P_cox = s$coefficients[1, 5], stringsAsFactors = FALSE)
}
sg <- list()
for (mk in c("idh", "codel")) {
  for (lv in levels(d[[mk]])) {
    ok <- !is.na(d[[mk]]) & d[[mk]] == lv
    sg[[length(sg) + 1]] <- subgroup(d[ok, ], paste0(toupper(mk), " ", lv), mk)
  }
}
for (lv in levels(d$grade)) sg[[length(sg) + 1]] <- subgroup(d[d$grade == lv, ], paste0("Grade ", lv), "grade")
for (lv in levels(d$cohort)) sg[[length(sg) + 1]] <- subgroup(d[d$cohort == lv, ], lv, "cohort")
sg <- do.call(rbind, sg); sg <- sg[!is.na(sg$HR), ]
write.csv(sg, "results/tables/tcga_molecular_subgroups.csv", row.names = FALSE)
say(""); say("== 亚组 =="); print(sg)

# 交互检验
it <- function(mk) {
  dd <- d[!is.na(d[[mk]]), ]
  f <- coxph(Surv(OS_mon, status) ~ group * dd[[mk]], data = dd)
  s <- summary(f)$coefficients
  paste(rownames(s), collapse = " | ")
}
say("交互项（group × marker）：")
for (mk in c("idh", "codel")) {
  dd <- d[!is.na(d[[mk]]), ]
  f <- coxph(Surv(OS_mon, status) ~ group * dd[[mk]], data = dd)
  s <- summary(f)$coefficients
  cat(mk, ":", paste(rownames(s), signif(s[, 5], 3), collapse = " ; "), "\n")
}

# ---------- 4. 图 ----------
pd <- d %>%
  select(risk, group, idh, codel, grade, cohort) %>%
  tidyr::pivot_longer(cols = c(idh, codel, grade), names_to = "marker", values_to = "level") %>%
  filter(!is.na(level))
pd$marker <- factor(pd$marker, levels = c("idh", "codel", "grade"),
                    labels = c("IDH mutation", "1p/19q codeletion", "WHO grade"))
p1 <- ggplot(pd, aes(x = level, y = risk, fill = level)) +
  geom_violin(alpha = 0.35, colour = NA, trim = TRUE) +
  geom_boxplot(width = 0.25, outlier.size = 0.6) +
  facet_wrap(~ marker, scales = "free_x") +
  labs(title = "Risk score by molecular marker (TCGA)", x = NULL, y = "Risk score") +
  theme_bw(base_size = 12) + theme(legend.position = "none")
ggsave("results/figures/Tcga_risk_by_marker.png", p1, width = 12, height = 4.5, dpi = 150)

ft <- rbind(
  data.frame(panel = "Adjusted Cox (risk group HR)", label = cox_tab$model[cox_tab$term == "groupHigh"],
             HR = cox_tab$HR[cox_tab$term == "groupHigh"],
             lower = cox_tab$lower[cox_tab$term == "groupHigh"],
             upper = cox_tab$upper[cox_tab$term == "groupHigh"],
             Pval = cox_tab$Pval[cox_tab$term == "groupHigh"], stringsAsFactors = FALSE),
  data.frame(panel = "Subgroups", label = sg$strata, HR = sg$HR, lower = sg$lower, upper = sg$upper,
             Pval = sg$P_cox, stringsAsFactors = FALSE)
)
ft$text <- sprintf("%.2f (%.2f–%.2f), P=%s", ft$HR, ft$lower, ft$upper, format.pval(ft$Pval, digits = 2, eps = 1e-16))
ft$label <- factor(ft$label, levels = rev(unique(ft$label)))
for (pp in unique(ft$panel)) {
  f <- ft[ft$panel == pp, ]
  p <- ggplot(f, aes(x = HR, y = label)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2, color = "#A93226") +
    geom_point(size = 2.2, color = "#A93226") +
    geom_text(aes(x = upper, label = text), hjust = 0, size = 3, colour = "grey20") +
    labs(x = "HR (95% CI)", y = NULL,
         title = ifelse(pp == "Subgroups", "TCGA molecular and clinical subgroups (median split within stratum)",
                        "Risk group (High vs Low) after adjustment in TCGA")) +
    theme_bw(base_size = 12) +
    theme(plot.margin = margin(6, 170, 6, 6))
  fn <- ifelse(pp == "Subgroups", "results/figures/Tcga_subgroup_forest.png",
               "results/figures/Tcga_molecular_forest.png")
  ggsave(fn, p, width = 10, height = max(4, 0.55 * nrow(f) + 1.8), dpi = 150)
  say("图已保存：", fn)
}

say("")
say("---- 解读 ----")
say("1) 若风险评分同时与 IDH 野生型、1p/19q 非共缺失相关，说明它部分捕捉了分子分型；")
say("2) 校正后风险分组 HR 仍显著则支持独立预后价值，但效应会缩小；")
say("3) 亚组内 HR 方向一致很重要；1p/19q 共缺失 / IDH 突变型事件数少，CI 宽属预期。")
