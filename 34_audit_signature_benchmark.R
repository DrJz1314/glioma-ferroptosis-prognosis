# ============================================================
# 34_audit_signature_benchmark.R
# 审计项 1：与三个已发表胶质瘤铁死亡预后签名做 benchmark
# 方法：各签名在队列内对基因做 z-score 后按原文献系数加权（不重拟合），
#       C-index 与 time-dependent AUC 与本研究 6 基因模型并列比较。
# 文献来源：
#   Chen 2021 Front Cell Dev Biol (11-gene)
#   Zheng 2021 J Cell Mol Med (12-gene)
#   Yun 2022 Front Oncol (7-gene, CRISPR-essential FRGs)
# ============================================================
suppressPackageStartupMessages({ library(survival); library(timeROC) })
say <- function(...) cat(paste0(...), "\n")
set.seed(2026)

m <- readRDS("results/model/cox_model.rds")

# coefficients copied from original papers' tables/formula
sig_list <- list(
  Chen2021_11 = c(AKR1C3=-0.120098473470357, ALOX12=-0.0122009713910145, CD44=0.214177710154476,
                  FANCD2=0.684183489406273, CRYAB=-0.104571744619555, MT1G=0.0523002991814781,
                  SAT1=0.17208169582249, HSPB1=0.0301696571931318, ZEB1=-0.371498258625237,
                  FADS2=-0.0378977482917486, NFE2L2=0.452805076174773),
  Zheng2021_12 = c(VDAC2=-0.5619, TP63=0.6461, NFE2L2=0.5302, MT3=0.2582,
                   MAP3K5=-0.4842, LAMP2=0.4203, HSPB1=0.4061, FANCD2=0.7676,
                   EIF2AK4=0.8435, DNAJB6=-0.9802, CHMP5=-0.6546, ARNTL=0.5196),
  Yun2022_7 = c(HSPA5=0.4181306, MTOR=-0.2335796, NFS1=-0.0372456, ISCU=0.8788312,
                EIF2S1=-0.2320588, AURKA=0.7371187, RPL8=-0.1765609)
)

cohorts <- list(
  TCGA = list(expr = readRDS("data/processed/TCGA_expr.rds"),
              clin = read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE),
              time = NULL),
  CGGA325 = list(file = "data/processed/val_CGGA325.rds"),
  CGGA693 = list(file = "data/processed/val_CGGA693.rds")
)

calc_metrics <- function(d, score) {
  d <- d[is.finite(d$OS_mon) & !is.na(d$status) & is.finite(score), ]
  d$score <- score[is.finite(d$OS_mon) & !is.na(d$status) & is.finite(score)]
  if (nrow(d) < 30 || sum(d$status) < 10) return(c(C_index=NA, AUC_36m=NA, AUC_60m=NA, HR_per_SD=NA))
  ci <- as.numeric(summary(coxph(Surv(OS_mon, status) ~ score, data=d))$concordance[1])
  hr <- summary(coxph(Surv(OS_mon, status) ~ score, data=d))$conf.int
  times <- c(36, 60); times <- times[times < max(d$OS_mon) * 0.9]
  auc <- tryCatch(as.numeric(timeROC(T=d$OS_mon, delta=d$status, marker=d$score,
                                     cause=1, times=times)$AUC), error=function(e) rep(NA, length(times)))
  a36 <- if (36 %in% times) auc[which(times==36)] else NA
  a60 <- if (60 %in% times) auc[which(times==60)] else NA
  c(C_index=ci, AUC_36m=a36, AUC_60m=a60, HR_per_SD=as.numeric(hr[1]))
}

rows <- list()
for (nm in names(cohorts)) {
  if (nm == "TCGA") {
    e <- cohorts[[nm]]$expr; cl <- cohorts[[nm]]$clin
    d <- data.frame(sample=cl$sample, OS_mon=cl$OS/30.44, status=cl$status)
  } else {
    x <- readRDS(cohorts[[nm]]$file); e <- x$expr; cl <- x$clin
    d <- data.frame(sample=colnames(e), OS_mon=cl$OS_mon, status=cl$status)
  }
  # 本研究模型：TCGA 用训练参数；外部队列用队列内 z-score（与 12_validation.R 相同）
  if (nm == "TCGA") {
    g <- m$genes; z <- t(scale(t(e[g, d$sample, drop=FALSE])))
    own <- as.numeric(colSums(m$beta * z))
  } else {
    g <- intersect(m$genes, rownames(e)); z <- t(scale(t(e[g, d$sample, drop=FALSE])))
    own <- as.numeric(colSums(m$beta[match(g, m$genes)] * z))
  }
  met <- calc_metrics(d, own)
  rows[[length(rows)+1]] <- data.frame(cohort=nm, signature="This study (6-gene)", n=nrow(d),
                                      events=sum(d$status), n_genes=length(g), missing="",
                                      t(met), check.names=FALSE)
  for (sn in names(sig_list)) {
    beta <- sig_list[[sn]]; present <- intersect(names(beta), rownames(e)); missing <- setdiff(names(beta), rownames(e))
    z <- t(scale(t(e[present, d$sample, drop=FALSE])))
    score <- as.numeric(colSums(beta[present] * z))
    met <- calc_metrics(d, score)
    rows[[length(rows)+1]] <- data.frame(cohort=nm, signature=sn, n=nrow(d),
                                        events=sum(d$status), n_genes=length(present),
                                        missing=paste(missing, collapse=";"),
                                        t(met), check.names=FALSE)
  }
}
res <- do.call(rbind, rows)
write.csv(res, "results/tables/audit_signature_benchmark.csv", row.names=FALSE)
print(res, row.names=FALSE)
say("\n输出：results/tables/audit_signature_benchmark.csv")
