# ============================================================
# 11_cox_model.R
# 用途：用 7 个核心基因在 TCGA 训练集上建 Cox 风险模型（方案 M6）
# 产出：Risk score公式（系数表）、KM、time-ROC、森林图、列线图、校准曲线、风险三联图
# 铁律：标准化参数（均值/标准差）、系数、分组阈值全部在这里定死并存档，验证集只套用
# ============================================================

suppressPackageStartupMessages({
  library(survival); library(survminer); library(timeROC)
  library(rms); library(ggplot2); library(pheatmap); library(MASS)
})
say <- function(...) cat(paste0(...), "\n")
dir.create("results/model", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# ---------- 1. 数据 ----------
expr <- readRDS("data/processed/TCGA_expr.rds")
cli  <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
core <- read.csv("results/tables/core_genes.csv", stringsAsFactors = FALSE)$gene
say("核心基因（", length(core), " 个）：", paste(core, collapse = ", "))

cli$OS_mon <- cli$OS / 30.44
dat <- data.frame(sample = cli$sample, OS_mon = cli$OS_mon, status = cli$status,
                  age = cli$age, sex = cli$sex, grade = cli$grade,
                  cohort = cli$cohort, stringsAsFactors = FALSE)
for (g in core) dat[[g]] <- as.numeric(expr[g, cli$sample])

# ---------- 2. 标准化参数（训练集定，永久存档） ----------
mu  <- sapply(core, function(g) mean(dat[[g]], na.rm = TRUE))
sds <- sapply(core, function(g) sd(dat[[g]], na.rm = TRUE))
for (g in core) dat[[paste0("z_", g)]] <- (dat[[g]] - mu[g]) / sds[g]
zcols <- paste0("z_", core)

# ---------- 3. 多因素 Cox + 向后逐步（AIC） ----------
fml_full <- as.formula(paste("Surv(OS_mon, status) ~", paste(zcols, collapse = " + ")))
fit_full <- coxph(fml_full, data = dat)
fit_step <- stepAIC(fit_full, direction = "backward", trace = FALSE)
fit <- fit_step
say("向后逐步 AIC 保留的基因：", paste(sub("^z_", "", names(coef(fit))), collapse = ", "))

s <- summary(fit)
coef_df <- data.frame(
  gene = sub("^z_", "", rownames(s$conf.int)),
  beta = s$coefficients[, 1],
  HR = s$conf.int[, 1],
  lower95 = s$conf.int[, 3],
  upper95 = s$conf.int[, 4],
  P = s$coefficients[, 5],
  row.names = NULL
)
write.csv(coef_df, "results/tables/model_coefficients.csv", row.names = FALSE)
print(coef_df)

# PH 假设
zph <- cox.zph(fit)
say("PH 假设检验（全局 P）：", signif(zph$table["GLOBAL", "p"], 3))

# ---------- 4. Risk score ----------
dat$risk <- as.numeric(predict(fit, newdata = dat, type = "lp"))
cut_off  <- median(dat$risk)
dat$group <- ifelse(dat$risk > cut_off, "High", "Low")
dat$group <- factor(dat$group, levels = c("Low", "High"))
say("Risk score中位数（分组阈值）：", round(cut_off, 4))
say("高低Risk group人数：", paste(names(table(dat$group)), table(dat$group), sep = "=", collapse = ", "))

# ---------- 5. KM + log-rank ----------
km <- survfit(Surv(OS_mon, status) ~ group, data = dat)
sd_km <- survdiff(Surv(OS_mon, status) ~ group, data = dat)
p_lr <- 1 - pchisq(sd_km$chisq, df = 1)
say("log-rank P = ", format.pval(p_lr, digits = 3, eps = 1e-16))

p_km <- ggsurvplot(km, data = dat, pval = TRUE, risk.table = TRUE, conf.int = FALSE,
                   palette = c("#2E86C1", "#C0392B"), xlab = "Time (months)", ylab = "Overall survival",
                   legend.title = "Risk group", legend.labs = c("Low risk", "High risk"),
                   title = "TCGA training set (n = 658)", ggtheme = theme_bw(base_size = 12))
png("results/figures/Model_KM_train.png", width = 1500, height = 1400, res = 150)
print(p_km); dev.off()

# ---------- 6. time-ROC + C-index ----------
roc <- timeROC(T = dat$OS_mon, delta = dat$status, marker = dat$risk,
               cause = 1, times = c(12, 36, 60), iid = TRUE)
auc <- as.numeric(roc$AUC)
say("time-ROC AUC（12/36/60 months)：", paste(round(auc, 3), collapse = " / "))
# 注意：本机 survival 版本的 concordance.formula 把“风险越大”当反方向处理，
# 会算出 1-C。稳妥做法是统一用 coxph 的 summary 取 C-index。
cindex <- as.numeric(summary(coxph(Surv(OS_mon, status) ~ risk, data = dat))$concordance[1])
say("C-index（表观，coxph 口径）：", round(cindex, 3))

# bootstrap 校正 C-index（1000 次）
set.seed(2026)
B <- 1000
opt <- numeric(B)
for (b in 1:B) {
  idx <- sample(nrow(dat), replace = TRUE)
  fb <- try(coxph(fml_full, data = dat[idx, ]), silent = TRUE)
  if (inherits(fb, "try-error")) next
  lp_b <- predict(fb, newdata = dat)
  opt[b] <- as.numeric(summary(coxph(Surv(dat$OS_mon, dat$status) ~ lp_b))$concordance[1])
}
say("bootstrap 平均乐观度：", round(mean(opt) - cindex, 3),
    "；校正后 C-index ≈", round(cindex - (mean(opt) - cindex), 3))

png("results/figures/Model_ROC_train.png", width = 1400, height = 1300, res = 150)
plot(roc, time = 12, col = "#2E86C1", title = FALSE, lwd = 2)
plot(roc, time = 36, col = "#27AE60", add = TRUE, lwd = 2)
plot(roc, time = 60, col = "#C0392B", add = TRUE, lwd = 2)
legend("bottomright", legend = paste0(c("12m", "36m", "60m"), " AUC=", round(auc, 3)),
       col = c("#2E86C1", "#27AE60", "#C0392B"), lwd = 2, bty = "n")
title("TCGA training set: time-dependent ROC"); dev.off()

# ---------- 7. 森林图 ----------
# 展示用数据集：标准化列去掉 z_ 前缀，避免森林图出现 z_ 变量名
disp_genes <- sub("^z_", "", names(coef(fit)))
dat_disp <- dat[, !names(dat) %in% core]
names(dat_disp) <- sub("^z_", "", names(dat_disp))
fml_disp <- as.formula(paste("Surv(OS_mon, status) ~", paste(disp_genes, collapse = " + ")))
fit_disp <- coxph(fml_disp, data = dat_disp)
p_forest <- ggforest(fit_disp, data = dat_disp, main = "Multivariable Cox model", fontsize = 0.9)
png("results/figures/Model_forest_train.png", width = 1500, height = 900, res = 150)
print(p_forest); dev.off()

# ---------- 8. 列线图 + 校准 ----------
dd <- datadist(dat); options(datadist = "dd")
dat$grade <- factor(dat$grade, levels = c("II", "III", "IV"))
f_nomo <- cph(Surv(OS_mon, status) ~ risk + age + sex + grade, data = dat, x = TRUE, y = TRUE, surv = TRUE)
surv_fun <- Survival(f_nomo)   # rms 的标准做法：用拟合对象的生存函数算概率
nomo <- nomogram(f_nomo, fun = list(function(x) surv_fun(12, x), function(x) surv_fun(36, x)),
                 funlabel = c("OS at 12 months", "OS at 36 months"), lp = FALSE)
png("results/figures/Model_nomogram.png", width = 1700, height = 1100, res = 150)
plot(nomo); dev.off()

for (t in c(12, 36, 60)) {
  cal <- calibrate(f_nomo, cmethod = "KM", method = "boot", u = t, m = floor(nrow(dat) / 4), B = 200)
  png(paste0("results/figures/Model_calibration_", t, "m.png"), width = 1200, height = 1100, res = 150)
  plot(cal, xlab = paste0("Predicted OS at ", t, " m"), ylab = paste0("Observed OS at ", t, " m"),
       subtitles = FALSE, main = paste0("Calibration (", t, " months)"))
  abline(0, 1, lty = 2, col = "grey50"); dev.off()
}

# ---------- 9. 风险三联图 ----------
ord <- order(dat$risk)
dat_s <- dat[ord, ]
dat_s$rank <- seq_len(nrow(dat_s))
p1 <- ggplot(dat_s, aes(x = rank, y = risk, color = group)) + geom_point(size = 1.2) +
  scale_color_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
  geom_vline(xintercept = sum(dat_s$group == "Low"), linetype = "dashed") +
  labs(x = NULL, y = "Risk score", title = "Risk score distribution") + theme_bw(base_size = 11) +
  theme(legend.position = "top", legend.title = element_blank())
p2 <- ggplot(dat_s, aes(x = rank, y = OS_mon, color = factor(status))) + geom_point(size = 1.2) +
  scale_color_manual(values = c(`0` = "#2E86C1", `1` = "#C0392B"), labels = c("Censored", "Dead")) +
  geom_vline(xintercept = sum(dat_s$group == "Low"), linetype = "dashed") +
  labs(x = NULL, y = "Follow-up (months)", title = "Survival status") + theme_bw(base_size = 11) +
  theme(legend.position = "top", legend.title = element_blank())
model_genes <- sub("^z_", "", names(coef(fit)))
mat <- t(scale(as.matrix(dat_s[, model_genes])))   # 按基因（列）标准化，再转成 基因×样本
hm <- pheatmap(mat, cluster_cols = FALSE, cluster_rows = FALSE, show_colnames = FALSE,
               annotation_col = data.frame(Group = dat_s$group, row.names = dat_s$sample),
               annotation_colors = list(Group = c(Low = "#2E86C1", High = "#C0392B")),
               color = colorRampPalette(c("#2E86C1", "white", "#C0392B"))(100),
               fontsize_row = 9, main = "Six-gene model (row z-score)", silent = TRUE)
library(patchwork)
png("results/figures/Model_risk_triple.png", width = 1500, height = 1700, res = 150)
print(wrap_elements(hm$gtable) / (p1 + p2) / plot_spacer() + plot_layout(heights = c(2, 1.4, 0.01)))
dev.off()

# ---------- 10. 存档（验证集只读这个文件） ----------
model <- list(
  genes = sub("^z_", "", names(coef(fit))),
  beta = as.numeric(coef(fit)),
  mu = mu, sds = sds,
  cut_off = cut_off,
  cox = fit,
  n_train = nrow(dat), events = sum(dat$status),
  auc = auc, cindex = cindex,
  session = list(R = R.version.string, glmnet = as.character(packageVersion("glmnet")),
                 survival = as.character(packageVersion("survival")))
)
saveRDS(model, "results/model/cox_model.rds")
write.csv(data.frame(gene = model$genes, beta = model$beta,
                     mean = model$mu[model$genes], sd = model$sds[model$genes]),
          "results/tables/model_frozen_parameters.csv", row.names = FALSE)

say("")
say("---- 验收 ----")
say("1) 高低Risk group KM 应分得开（log-rank P < 0.001 常见）；")
say("2) C-index 0.70–0.85 属正常；若 >0.9 要警惕信息泄漏；")
say("3) 校准曲线应贴近对角线。")
say("下一步：Rscript scripts/12_validation.R（CGGA / GSE13041 / GSE83300 外部验证）")
