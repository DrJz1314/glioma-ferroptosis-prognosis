# ============================================================
# 45_immune_purity_sensitivity.R
# 用途：回应 reviewer：免疫结论是否受肿瘤纯度/间质成分混杂影响。
# 用 xCell 的 ImmuneScore / StromaScore / MicroenvironmentScore 作为免疫/间质/纯度代理，
# 在 TCGA 中比较风险评分与这些评分的相关，并在多因素 Cox 中额外校正三者（以及年龄/分级）。
# 产出：results/tables/immune_purity_xcell_sensitivity.csv
# ============================================================
suppressPackageStartupMessages({ library(survival) })
say <- function(...) cat(paste0(...), "\n")
m <- readRDS("results/model/cox_model.rds")
expr <- readRDS("data/processed/TCGA_expr.rds")
cli <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
cli$OS_mon <- cli$OS / 30.44
risk <- rep(0, nrow(cli))
for (k in seq_along(m$genes)) {
  g <- m$genes[k]
  risk <- risk + (as.numeric(expr[g, cli$sample]) - m$mu[g]) / m$sds[g] * m$beta[k]
}
cli$risk <- risk
xc <- read.csv("results/tables/immune_xcell_tcga.csv", row.names = 1, check.names = FALSE)
xc$sample <- rownames(xc)
d <- merge(cli, xc[, c("sample","ImmuneScore","StromaScore","MicroenvironmentScore")],
           by = "sample", all.x = TRUE)
d <- d[!is.na(d$OS_mon) & d$OS_mon > 0 & !is.na(d$status), ]
d$age10 <- d$age / 10
d$sex_male <- as.integer(toupper(d$sex) == "MALE")
d$grade <- factor(d$grade, levels = c("II","III","IV"))
d$risk_sd <- as.numeric(scale(d$risk))
res <- list()
for (v in c("ImmuneScore","StromaScore","MicroenvironmentScore")) {
  ct <- cor.test(d$risk_sd, d[[v]], method = "spearman", exact = FALSE)
  res[[length(res)+1]] <- data.frame(analysis = "Spearman with risk score", variable = v,
                                      estimate = unname(ct$estimate), P = ct$p.value, n = nrow(d))
}
f0 <- coxph(Surv(OS_mon, status) ~ risk_sd + age10 + sex_male + grade, data = d)
res[[length(res)+1]] <- data.frame(analysis = "Cox adjusted for age/sex/grade", variable = "risk_sd",
                                    estimate = exp(coef(f0)["risk_sd"]), P = summary(f0)$coef["risk_sd","Pr(>|z|)"], n = f0$n)
for (v in c("ImmuneScore","StromaScore","MicroenvironmentScore")) {
  f <- coxph(as.formula(paste("Surv(OS_mon, status) ~ risk_sd + age10 + sex_male + grade +", v)), data = d)
  s <- summary(f)$coef["risk_sd", ]
  res[[length(res)+1]] <- data.frame(analysis = paste0("Cox + ", v), variable = "risk_sd (per SD)",
                                      estimate = exp(s[1]), P = s[5], n = f$n)
}
f_all <- coxph(Surv(OS_mon, status) ~ risk_sd + age10 + sex_male + grade +
                 ImmuneScore + StromaScore + MicroenvironmentScore, data = d)
s <- summary(f_all)$coef["risk_sd", ]
res[[length(res)+1]] <- data.frame(analysis = "Cox + all xCell scores", variable = "risk_sd (per SD)",
                                    estimate = exp(s[1]), P = s[5], n = f_all$n)
out <- do.call(rbind, res)
write.csv(out, "results/tables/immune_purity_xcell_sensitivity.csv", row.names = FALSE)
print(out, digits = 3)
