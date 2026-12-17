# 第二轮审稿回应：增殖/细胞周期 comparator 与 GSE131928 患者级 pseudobulk
suppressPackageStartupMessages({ library(survival); library(data.table) })
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

# ---------- 1. High-risk vs proliferation comparator ----------
m <- readRDS("results/model/cox_model.rds")
risk_tcga <- function(e, cl) {
  z <- sapply(m$genes, function(g) (e[g, ] - m$mu[g]) / m$sds[g])
  r <- as.numeric(z %*% m$beta); names(r) <- colnames(e); r[cl$sample]
}
cindex <- function(time, status, lp) as.numeric(summary(coxph(Surv(time, status) ~ lp))$concordance[1])

res <- list(); detail <- list()

# TCGA
e <- readRDS("data/processed/TCGA_expr.rds")
cl <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
risk <- risk_tcga(e, cl); cl$OS_mon <- cl$OS / 30.44
s_t <- readRDS("data/processed/ssgsea_hallmark_TCGA.rds")
prolif_paths <- c("HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT","HALLMARK_MYC_TARGETS_V1","HALLMARK_MYC_TARGETS_V2")
prolif_paths <- intersect(prolif_paths, rownames(s_t))
pz <- s_t[prolif_paths, cl$sample, drop = FALSE]
prolif <- colMeans(t(scale(t(pz))))
mki <- as.numeric(scale(as.numeric(e["MKI67", cl$sample])))
d <- data.frame(time=cl$OS_mon, status=cl$status, risk=risk, prolif=prolif, mki=mki)
d <- d[is.finite(d$time) & d$time>0 & !is.na(d$status) & is.finite(d$risk) & is.finite(d$prolif) & is.finite(d$mki),]
d$risk_z <- as.numeric(scale(d$risk)); d$prolif_z <- as.numeric(scale(d$prolif))
d$grp <- factor(ifelse(d$risk > median(d$risk), "High","Low"), levels=c("Low","High"))
lr <- survdiff(Surv(time,status)~grp, data=d)
# multivariable
mv <- coxph(Surv(time,status) ~ risk_z + prolif_z, data=d)
sm <- summary(mv)
res$TCGA <- data.frame(cohort="TCGA", n=nrow(d),
  cindex_risk=cindex(d$time,d$status,d$risk_z), cindex_prolif=cindex(d$time,d$status,d$prolif_z), cindex_MKI67=cindex(d$time,d$status,d$mki),
  HR_risk_raw=summary(coxph(Surv(time,status)~risk_z,data=d))$conf.int[1,1],
  HR_prolif_raw=summary(coxph(Surv(time,status)~prolif_z,data=d))$conf.int[1,1],
  HR_risk_adj=sm$conf.int["risk_z",1], lo_risk_adj=sm$conf.int["risk_z",3], hi_risk_adj=sm$conf.int["risk_z",4],
  P_risk_adj=sm$coefficients["risk_z",5],
  HR_prolif_adj=sm$conf.int["prolif_z",1], lo_prolif_adj=sm$conf.int["prolif_z",3], hi_prolif_adj=sm$conf.int["prolif_z",4],
  P_prolif_adj=sm$coefficients["prolif_z",5],
  logrank_P=1-pchisq(lr$chisq,1), rho_risk_prolif=cor(d$risk, d$prolif, method="spearman"),
  rho_risk_MKI67=cor(d$risk,d$mki,method="spearman"),
  rho_prolif_MKI67=cor(d$prolif,d$mki,method="spearman"), stringsAsFactors=FALSE)

# CGGA693 (5-gene; cohort-internal z)
cg <- readRDS("data/processed/val_CGGA693.rds")
g5 <- intersect(m$genes, rownames(cg$expr)); zc <- t(scale(t(cg$expr[g5,,drop=FALSE])))
beta5 <- m$beta[match(g5,m$genes)]
rk <- as.numeric(colSums(beta5*zc)); names(rk) <- colnames(cg$expr)
s_c <- readRDS("data/processed/ssgsea_hallmark_CGGA693.rds")
pp <- intersect(prolif_paths, rownames(s_c)); pzd <- s_c[pp, colnames(cg$expr), drop=FALSE]
prolif_c <- colMeans(t(scale(t(pzd))))
mki_c <- as.numeric(scale(as.numeric(cg$expr["MKI67", colnames(cg$expr)])))
clc <- cg$clin; rownames(clc) <- clc$CGGA_ID
dc <- data.frame(time=clc[colnames(cg$expr),"OS_mon"], status=clc[colnames(cg$expr),"status"], risk=rk, prolif=prolif_c, mki=mki_c)
names(dc)[1:2] <- c("time","status")
dc <- dc[is.finite(dc$time)&dc$time>0&!is.na(dc$status)&is.finite(dc$risk)&is.finite(dc$prolif)&is.finite(dc$mki),]
dc$risk_z <- as.numeric(scale(dc$risk)); dc$prolif_z <- as.numeric(scale(dc$prolif))
mvc <- coxph(Surv(time,status) ~ risk_z + prolif_z, data=dc); smc <- summary(mvc)
res$CGGA693 <- data.frame(cohort="CGGA693", n=nrow(dc),
  cindex_risk=cindex(dc$time,dc$status,dc$risk_z), cindex_prolif=cindex(dc$time,dc$status,dc$prolif_z), cindex_MKI67=cindex(dc$time,dc$status,dc$mki),
  HR_risk_raw=summary(coxph(Surv(time,status)~risk_z,data=dc))$conf.int[1,1],
  HR_prolif_raw=summary(coxph(Surv(time,status)~prolif_z,data=dc))$conf.int[1,1],
  HR_risk_adj=smc$conf.int["risk_z",1], lo_risk_adj=smc$conf.int["risk_z",3], hi_risk_adj=smc$conf.int["risk_z",4],
  P_risk_adj=smc$coefficients["risk_z",5],
  HR_prolif_adj=smc$conf.int["prolif_z",1], lo_prolif_adj=smc$conf.int["prolif_z",3], hi_prolif_adj=smc$conf.int["prolif_z",4],
  P_prolif_adj=smc$coefficients["prolif_z",5],
  logrank_P=NA, rho_risk_prolif=cor(dc$risk,dc$prolif,method="spearman"),
  rho_risk_MKI67=cor(dc$risk,dc$mki,method="spearman"),
  rho_prolif_MKI67=cor(dc$prolif,dc$mki,method="spearman"), stringsAsFactors=FALSE)

out <- do.call(rbind,res); write.csv(out,"results/tables/proliferation_comparator.csv",row.names=FALSE)
say("== proliferation comparator =="); print(out)

# ---------- 2. GSE131928 malignant-cell pseudobulk by patient ----------
cells <- readRDS("data/processed/neftel_cells_scores.rds")
mal <- cells[CellAssignment == "Malignant"]
mal[, patient := sub("^(MGH[0-9]+|BT[0-9]+).*", "\\1", cell)]
pb <- mal[, .(n_malignant=.N, core_score=mean(core_score), ferroptosis_score=mean(ferroptosis_score),
              ferroptosis_score_incl_core=mean(ferroptosis_score_incl_core)), by=patient]
pb <- pb[n_malignant >= 20]
ct <- suppressWarnings(cor.test(pb$core_score, pb$ferroptosis_score, method="spearman", exact=FALSE))
cti <- suppressWarnings(cor.test(pb$core_score, pb$ferroptosis_score_incl_core, method="spearman", exact=FALSE))
# also report mean cell-level score for the same patients
write.csv(pb,"results/tables/GSE131928_patient_pseudobulk.csv",row.names=FALSE)
out2 <- data.frame(level="patient_pseudobulk", n_patients=nrow(pb),
  rho_excl_core=unname(ct$estimate), P_excl_core=ct$p.value,
  rho_incl_core=unname(cti$estimate), P_incl_core=cti$p.value, min_cells=20)
write.csv(out2,"results/tables/GSE131928_patient_pseudobulk_summary.csv",row.names=FALSE)
say("== GSE131928 pseudobulk (>=20 malignant cells/patient) =="); print(out2)
say("patients:", paste(pb$patient, collapse=", "))
