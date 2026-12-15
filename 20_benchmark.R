# ============================================================
# 20_benchmark.R
# 用途：模型增量价值 benchmark（不依赖外部文献基因列表）
#   ① TCGA：临床模型（年龄+性别+分级 / +IDH+1p19q）加风险评分后的 C-index 增量与 LRT
#   ② CGGA 合并：临床/分子基线模型加风险评分后的 C-index 增量与 LRT
#   ③ 与通用铁死亡活性（FerrDb 564 基因 ssGSEA）对比：与风险分相关 + 单变量 C-index
# 输入：TCGA_expr.rds、TCGA_clinical.csv、TCGA_molecular_subtype.csv
#       val_CGGA325.rds、val_CGGA693.rds、ferrdb_gene_set.csv、cox_model.rds
# 产物：results/tables/benchmark_incremental.csv、benchmark_ferrdb_score.csv
#       results/figures/Benchmark_cindex.png
# ============================================================

if (!dir.exists(".home")) dir.create(".home")
Sys.setenv(HOME = normalizePath(".home"))

suppressPackageStartupMessages({
  library(survival); library(GSVA); library(ggplot2); library(dplyr)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

m <- readRDS("results/model/cox_model.rds")
expr <- readRDS("data/processed/TCGA_expr.rds")
cli <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
su <- read.csv("data/processed/TCGA_molecular_subtype.csv", stringsAsFactors = FALSE)

# ---- TCGA 数据准备 ----
z <- sapply(m$genes, function(g) (expr[g, ] - m$mu[g]) / m$sds[g])
risk <- as.numeric(z %*% m$beta)
d <- data.frame(sample = cli$sample, patient = cli$patient,
                age = suppressWarnings(as.numeric(cli$age)),
                sex = factor(cli$sex, levels = c("FEMALE", "MALE")),
                grade = factor(cli$grade, levels = c("II", "III", "IV")),
                OS_mon = as.numeric(cli$OS) / 30.44,
                status = as.numeric(cli$status),
                risk = risk[match(cli$sample, colnames(expr))],
                stringsAsFactors = FALSE)
su <- su[!duplicated(su$patient), ]
d <- merge(d, su[, c("patient", "subtype")], by = "patient", all.x = TRUE)
d$idh <- NA_character_; d$codel <- NA_character_
d$idh[grepl("IDHmut", d$subtype)] <- "Mutant"
d$idh[d$subtype %in% c("LGG_IDHwt", "GBM_IDHwt")] <- "Wildtype"
d$codel[grepl("non-codel", d$subtype)] <- "Non-codel"
d$codel[d$subtype == "LGG_IDHmut-codel"] <- "Codel"
d$codel[d$subtype %in% c("LGG_IDHwt", "GBM_IDHwt")] <- "Non-codel"
d$idh <- factor(d$idh, levels = c("Wildtype", "Mutant"))
d$codel <- factor(d$codel, levels = c("Non-codel", "Codel"))
d$age10 <- d$age / 10
d <- d[is.finite(d$OS_mon) & d$OS_mon > 0 & is.finite(d$risk), ]
d$risk_z <- as.numeric(scale(d$risk))

cindex <- function(fit) as.numeric(summary(fit)$concordance[1])
add_row <- function(cohort, base_label, f_base, f_full, data_name, term = "risk_z") {
  b <- coxph(f_base, data = data_name)
  fu <- coxph(f_full, data = data_name)
  lr <- anova(b, fu)
  p_lrt <- lr$`Pr(>|Chi|)`[2]
  data.frame(cohort = cohort, model = base_label, n = fu$n, events = fu$nevent,
             c_base = cindex(b), c_full = cindex(fu), delta_c = cindex(fu) - cindex(b),
             LRT_P = p_lrt, stringsAsFactors = FALSE)
}

ben <- list()
ben[[1]] <- add_row("TCGA", "年龄+性别+分级", Surv(OS_mon, status) ~ age10 + sex + grade,
                    Surv(OS_mon, status) ~ age10 + sex + grade + risk_z, d)
ben[[2]] <- add_row("TCGA", "年龄+性别+分级+IDH+1p19q",
                    Surv(OS_mon, status) ~ age10 + sex + grade + idh + codel,
                    Surv(OS_mon, status) ~ age10 + sex + grade + idh + codel + risk_z, d)

# ---- CGGA_325 + CGGA_693 合并 ----
load_cgga <- function(file, label) {
  x <- readRDS(file); e <- x$expr; cl <- x$clin
  g <- intersect(m$genes, rownames(e))
  zz <- t(scale(t(e[g, , drop = FALSE])))
  beta <- m$beta[match(g, m$genes)]
  r <- as.numeric(colSums(beta * zz, na.rm = TRUE))
  clean <- function(v) { v <- trimws(as.character(v)); v[v %in% c("", "NA", "na", "N/A", "unknown", "Unknown")] <- NA; v }
  data.frame(cohort = label, sample = colnames(e), OS_mon = cl$OS_mon, status = cl$status,
             risk = r, age = suppressWarnings(as.numeric(cl$Age)),
             grade = factor(sub("WHO ", "", clean(cl$Grade)), levels = c("II", "III", "IV")),
             idh = factor(clean(cl$IDH_mutation_status), levels = c("Wildtype", "Mutant")),
             codel = factor(clean(cl[["1p19q_codeletion_status"]]), levels = c("Non-codel", "Codel")),
             mgmt = factor(clean(cl$MGMTp_methylation_status), levels = c("un-methylated", "methylated")),
             stringsAsFactors = FALSE)
}
cg <- rbind(load_cgga("data/processed/val_CGGA325.rds", "CGGA325"),
            load_cgga("data/processed/val_CGGA693.rds", "CGGA693"))
cg <- cg[is.finite(cg$OS_mon) & cg$OS_mon > 0 & is.finite(cg$risk) & !is.na(cg$status), ]
cg$risk_z <- ave(cg$risk, cg$cohort, FUN = function(x) as.numeric(scale(x)))
cg$age10 <- cg$age / 10
cg$cohort <- factor(cg$cohort)

ben[[3]] <- add_row("CGGA pooled", "年龄+分级+队列", Surv(OS_mon, status) ~ age10 + grade + cohort,
                    Surv(OS_mon, status) ~ age10 + grade + cohort + risk_z, cg)
ben[[4]] <- add_row("CGGA pooled", "年龄+分级+队列+IDH+1p19q+MGMT",
                    Surv(OS_mon, status) ~ age10 + grade + cohort + idh + codel + mgmt,
                    Surv(OS_mon, status) ~ age10 + grade + cohort + idh + codel + mgmt + risk_z, cg)
ben <- do.call(rbind, ben)
write.csv(ben, "results/tables/benchmark_incremental.csv", row.names = FALSE)
say("== 临床/分子基线模型加风险评分后的 C-index 增量 ==")
print(ben)

# ---- FerrDb 564 基因 ssGSEA 对比 ----
fd <- read.csv("data/metadata/ferrdb_gene_set.csv", stringsAsFactors = FALSE)
say("FerrDb 表列名：", paste(names(fd), collapse = ", "))
gcol <- intersect(c("gene", "symbol", "hugo_symbol", "Gene", "Symbol", "gene_symbol"), names(fd))[1]
if (is.na(gcol)) gcol <- names(fd)[apply(fd, 2, function(x) sum(x %in% rownames(expr))) == nrow(fd)][1]
fd_genes <- unique(trimws(as.character(fd[[as.character(gcol)]])))
fd_genes <- fd_genes[fd_genes %in% rownames(expr) | fd_genes %in% rownames(cg)]
gs_fd <- list(FerrDb = fd_genes)

# TCGA
mat_t <- expr[intersect(fd_genes, rownames(expr)), d$sample, drop = FALSE]
mat_t <- mat_t[apply(is.finite(mat_t), 1, all), , drop = FALSE]
say("FerrDb 匹配基因（TCGA，无缺失）：", nrow(mat_t))
z_t <- t(scale(t(mat_t)))
d$ferrdb_score <- colMeans(z_t, na.rm = TRUE)
# CGGA693
cg693 <- cg[cg$cohort == "CGGA693", ]
e693 <- readRDS("data/processed/val_CGGA693.rds")$expr
mat_c <- e693[intersect(fd_genes, rownames(e693)), cg693$sample, drop = FALSE]
mat_c <- mat_c[apply(is.finite(mat_c), 1, all), , drop = FALSE]
say("FerrDb 匹配基因（CGGA693，无缺失）：", nrow(mat_c))
z_c <- t(scale(t(mat_c)))
cg693$ferrdb_score <- colMeans(z_c, na.rm = TRUE)
cg$ferrdb_score <- NA_real_
cg$ferrdb_score[match(cg693$sample, cg$sample)] <- cg693$ferrdb_score

fd_tab <- list()
fd_tab[[1]] <- data.frame(cohort = "TCGA", n = nrow(d), rho_risk = suppressWarnings(cor.test(d$risk, d$ferrdb_score, method = "spearman"))$estimate,
                          P_rho = suppressWarnings(cor.test(d$risk, d$ferrdb_score, method = "spearman"))$p.value,
                          cindex_risk = cindex(coxph(Surv(OS_mon, status) ~ risk_z, data = d)),
                          cindex_ferrdb = cindex(coxph(Surv(OS_mon, status) ~ ferrdb_score, data = d)))
fd_tab[[2]] <- data.frame(cohort = "CGGA693", n = nrow(cg693),
                          rho_risk = suppressWarnings(cor.test(cg693$risk_z, cg693$ferrdb_score, method = "spearman"))$estimate,
                          P_rho = suppressWarnings(cor.test(cg693$risk_z, cg693$ferrdb_score, method = "spearman"))$p.value,
                          cindex_risk = cindex(coxph(Surv(OS_mon, status) ~ risk_z, data = cg693)),
                          cindex_ferrdb = cindex(coxph(Surv(OS_mon, status) ~ ferrdb_score, data = cg693)))
fd_tab <- do.call(rbind, fd_tab)
write.csv(fd_tab, "results/tables/benchmark_ferrdb_score.csv", row.names = FALSE)
say("== 风险评分 vs FerrDb 铁死亡活性得分 ==")
print(fd_tab)

# ---- 图：C-index 对比 ----
pd <- rbind(
  data.frame(group = paste(ben$cohort, ben$model, sep = "\n"), model = "Base", C = ben$c_base),
  data.frame(group = paste(ben$cohort, ben$model, sep = "\n"), model = "+Risk score", C = ben$c_full)
)
pd$group <- factor(pd$group, levels = unique(pd$group))
p <- ggplot(pd, aes(x = group, y = C, fill = model)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", C)), position = position_dodge(width = 0.75), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c(Base = "#7F8C8D", "+Risk score" = "#C0392B")) +
  coord_flip() + ylim(0, 1) +
  labs(x = NULL, y = "C-index", title = "Incremental prognostic value of the risk score over clinical/molecular models",
       fill = NULL) +
  theme_bw(base_size = 11)
ggsave("results/figures/Benchmark_cindex.png", p, width = 8.5, height = 5.5, dpi = 150)
say("图已保存：results/figures/Benchmark_cindex.png")
say("完成。")
