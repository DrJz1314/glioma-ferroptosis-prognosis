# ============================================================
# 13_clinical_independence.R
# 用途：把风险评分与年龄、性别、分级、队列（GBM/LGG）放在一起，检验它是不是独立预后因素（方案 M8 前半）
# 产出：单因素/多因素 Cox 表 + 森林图；分层 KM（GBM、LGG、II/III/IV 级）；亚组 HR 森林图
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(survminer); library(ggplot2)
})
say <- function(...) cat(paste0(...), "\n")
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

dat <- read.csv("results/tables/validation_groups.csv", stringsAsFactors = FALSE)  # 仅取训练集用不到
expr <- readRDS("data/processed/TCGA_expr.rds")
cli  <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
m    <- readRDS("results/model/cox_model.rds")

cli$OS_mon <- cli$OS / 30.44
cli$risk <- 0                               # 用冻结参数：z 后乘 β 再加和
for (k in seq_along(m$genes)) {
  gname <- m$genes[k]
  cli$risk <- cli$risk + (as.numeric(expr[gname, cli$sample]) - m$mu[gname]) / m$sds[gname] * m$beta[k]
}
cli$group <- factor(ifelse(cli$risk > m$cut_off, "High", "Low"), levels = c("Low", "High"))
cli$age10 <- cli$age / 10
cli$cohort <- factor(cli$cohort, levels = c("LGG", "GBM"))
cli$grade  <- factor(cli$grade, levels = c("II", "III", "IV"))
d <- cli[!is.na(cli$OS_mon) & cli$OS_mon > 0 & !is.na(cli$status), ]
say("分析样本：", nrow(d), "；事件 ", sum(d$status), "；分级缺失 ", sum(is.na(d$grade)))

covs <- list(
  "风险评分（高 vs 低）" = "group",
  "年龄（每 10 岁）" = "age10",
  "性别（男 vs 女）" = "sex",
  "WHO 分级（III vs II）" = "gradeIII",
  "WHO 分级（IV vs II）" = "gradeIV",
  "队列（GBM vs LGG）" = "cohortGBM"
)
d$gradeIII <- as.integer(d$grade == "III")
d$gradeIV  <- as.integer(d$grade == "IV")
d$cohortGBM <- as.integer(d$cohort == "GBM")
d$sex_male <- as.integer(toupper(d$sex) == "MALE")

uni <- do.call(rbind, lapply(names(covs), function(lbl) {
  v <- covs[[lbl]]
  if (v == "sex") v <- "sex_male"
  f <- as.formula(paste("Surv(OS_mon, status) ~", v))
  s <- summary(coxph(f, data = d))
  data.frame(变量 = lbl, HR = s$conf.int[1, 1], lower = s$conf.int[1, 3],
             upper = s$conf.int[1, 4], P = s$coefficients[1, 5], row.names = NULL)
}))
say("--- 单因素 Cox ---"); print(uni, digits = 3)

# 队列（GBM/LGG）与分级 IV 完全共线（GBM 恒为 IV 级），放进同一模型会 NA，
# 因此多因素用 分级 代表组织学级别，队列只在亚组分析里用
mul <- summary(coxph(Surv(OS_mon, status) ~ group + age10 + sex_male + grade, data = d))
mul_df <- data.frame(
  变量 = c("风险评分（高 vs 低）", "年龄（每 10 岁）", "性别（男 vs 女）",
           "分级（III vs II）", "分级（IV vs II）"),
  HR = mul$conf.int[, 1], lower = mul$conf.int[, 3], upper = mul$conf.int[, 4],
  P = mul$coefficients[, 5], row.names = NULL)
say("--- 多因素 Cox ---"); print(mul_df, digits = 3)
write.csv(rbind(cbind(模型 = "单因素", uni), cbind(模型 = "多因素", mul_df)),
          "results/tables/clinical_independence.csv", row.names = FALSE)

# PH 检查
zph <- cox.zph(coxph(Surv(OS_mon, status) ~ group + age10 + sex_male + grade, data = d))
say("多因素模型 PH 全局 P：", signif(zph$table["GLOBAL", "p"], 3))
print(round(zph$table, 4))

# ---------- 森林图 ----------
en <- c("风险评分（高 vs 低）" = "Risk score (High vs Low)", "年龄（每 10 岁）" = "Age (per 10 years)",
        "性别（男 vs 女）" = "Sex (male vs female)", "WHO 分级（III vs II）" = "Grade III vs II",
        "WHO 分级（IV vs II）" = "Grade IV vs II", "队列（GBM vs LGG）" = "Cohort (GBM vs LGG)",
        "分级（III vs II）" = "Grade III vs II", "分级（IV vs II）" = "Grade IV vs II")
fp <- rbind(data.frame(模型 = "Univariable", uni), data.frame(模型 = "Multivariable", mul_df))
fp$模型 <- factor(fp$模型, levels = c("Univariable", "Multivariable"))
fp$变量 <- factor(en[fp$变量], levels = rev(unique(en[fp$变量])))
p <- ggplot(fp, aes(x = HR, y = 变量, colour = 模型, shape = 模型)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.4)) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.18,
                 position = position_dodge(width = 0.4)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  scale_x_log10() + scale_colour_manual(values = c("Univariable" = "#7F8C8D", "Multivariable" = "#C0392B")) +
  labs(x = "HR (95% CI, log scale)", y = NULL, title = "Univariable and multivariable Cox models") +
  theme_bw(base_size = 11) + theme(legend.position = "top", legend.title = element_blank())
png("results/figures/Clinical_forest.png", width = 1500, height = 1000, res = 150)
print(p); dev.off()

# ---------- 亚组分析（连续风险评分，避免亚组内重新二分类） ----------
# Reviewer #18: 不同亚组各自中位数切分不可比；改用同一连续评分（按训练集 SD 缩放），
# 报告每亚组 C-index / HR per SD，并补充 interaction LRT。
sd_train <- sd(d$risk, na.rm = TRUE)
d$risk_sd <- d$risk / sd_train
# 亚组 KM 图中不再使用亚组内中位数二分类；保留固定训练切点的分层图在 Clinical_KM_* 供探索，不作为主结论
km_plot_fixed <- function(sub, title, fname) {
  if (nrow(sub) < 30 || length(unique(sub$group)) < 2) { say("跳过 ", title, "（样本不足或固定切点后无两组）"); return(invisible()) }
  fit <- survfit(Surv(OS_mon, status) ~ group, data = sub)
  pk <- ggsurvplot(fit, data = sub, pval = TRUE, palette = c("#2E86C1", "#C0392B"),
                   legend.title = "Risk group", legend.labs = c("Low risk", "High risk"),
                   title = paste0(title, " (n=", nrow(sub), ", fixed training cutoff)"),
                   xlab = "Time (months)", ylab = "Overall survival",
                   ggtheme = theme_bw(base_size = 11))
  png(fname, width = 1300, height = 1200, res = 150); print(pk); dev.off()
}
km_plot_fixed(subset(d, cohort == "GBM"), "GBM subgroup", "results/figures/Clinical_KM_GBM.png")
km_plot_fixed(subset(d, cohort == "LGG"), "LGG subgroup", "results/figures/Clinical_KM_LGG.png")
for (g in c("II", "III", "IV")) km_plot_fixed(subset(d, grade == g), paste0("Grade ", g), paste0("results/figures/Clinical_KM_grade", g, ".png"))

subs <- list("全部" = d, "GBM" = subset(d, cohort == "GBM"), "LGG" = subset(d, cohort == "LGG"),
             "II 级" = subset(d, grade == "II"), "III 级" = subset(d, grade == "III"),
             "IV 级" = subset(d, grade == "IV"), "≤50 岁" = subset(d, age <= 50),
             ">50 岁" = subset(d, age > 50), "男性" = subset(d, sex_male == 1),
             "女性" = subset(d, sex_male == 0))
sg <- do.call(rbind, lapply(names(subs), function(k) {
  s0 <- subs[[k]]
  if (nrow(s0) < 30 || sum(s0$status) < 10) return(NULL)
  s  <- summary(coxph(Surv(OS_mon, status) ~ risk_sd, data = s0))
  ci <- as.numeric(summary(coxph(Surv(OS_mon, status) ~ risk_sd, data = s0))$concordance[1])
  data.frame(亚组 = k, n = nrow(s0), events = sum(s0$status), cindex = ci,
             HR = s$conf.int[1, 1], lower = s$conf.int[1, 3],
             upper = s$conf.int[1, 4], P = s$coefficients[1, 5],
             scale = "per 1 SD of training risk score", row.names = NULL)
}))

# Interaction tests（LRT：无交互 vs 有交互 Cox 模型）
interaction_one <- function(var_name, data) {
  dd <- data[!is.na(data[[var_name]]), ]
  f0 <- as.formula(paste("Surv(OS_mon, status) ~ risk_sd + factor(", var_name, ")"))
  f1 <- as.formula(paste("Surv(OS_mon, status) ~ risk_sd * factor(", var_name, ")"))
  m0 <- coxph(f0, data = dd); m1 <- coxph(f1, data = dd)
  a <- anova(m0, m1)
  data.frame(subgroup = var_name, n = nrow(dd), events = sum(dd$status),
             df = a$Df[2], LRT_chisq = a$Chisq[2], P_interaction = a$`Pr(>|Chi|)`[2])
}
int_tests <- rbind(
  interaction_one("grade", d),
  interaction_one("age_grp", transform(d, age_grp = factor(ifelse(age > 50, ">50", "<=50"), levels = c("<=50", ">50")))),
  interaction_one("sex_male", d),
  interaction_one("cohort", d)
)
write.csv(int_tests, "results/tables/subgroup_interaction_tests.csv", row.names = FALSE)
write.csv(sg, "results/tables/subgroup_HR.csv", row.names = FALSE)
print(sg, digits = 3)
sg$sub_en <- c("全部" = "All", "GBM" = "GBM", "LGG" = "LGG", "II 级" = "Grade II",
               "III 级" = "Grade III", "IV 级" = "Grade IV", "≤50 岁" = "Age <= 50",
               ">50 岁" = "Age > 50", "男性" = "Male", "女性" = "Female")[sg$亚组]
sg$sub_en <- factor(sg$sub_en, levels = rev(sg$sub_en))
p2 <- ggplot(sg, aes(x = HR, y = sub_en)) + geom_point(size = 2.8, colour = "#C0392B") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.15, colour = "#C0392B") +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  scale_x_log10() + labs(x = "HR per 1 SD risk score (95% CI)", y = NULL, title = "Subgroup analysis (continuous score)") +
  theme_bw(base_size = 11)
png("results/figures/Clinical_subgroup_forest.png", width = 1400, height = 1100, res = 150)
print(p2); dev.off()

say("")
say("---- 验收 ----")
say("1) 多因素里风险评分应仍显著（HR>1, P<0.05），否则'独立预后'站不住；")
say("2) 分级与队列常常吞掉部分效应，若风险评分在多因素里变弱，说明它与分级共线，论文要老实写；")
say("3) 亚组森林图按连续评分 HR per SD 报告；交互检验见 results/tables/subgroup_interaction_tests.csv。")
say("下一步：Rscript scripts/14_immune.R")
