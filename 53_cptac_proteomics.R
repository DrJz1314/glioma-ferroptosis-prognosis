suppressPackageStartupMessages({library(survival); library(ggplot2); library(patchwork)})
dir.create("results/tables", showWarnings=FALSE, recursive=TRUE)
dir.create("results/figures", showWarnings=FALSE, recursive=TRUE)
clin <- read.csv("data/raw/cptac_gbm/cptac_gbm_clinical_raw.csv", check.names=FALSE, stringsAsFactors=FALSE)
long <- read.csv("data/raw/cptac_gbm/cptac_gbm_genes_long.csv", stringsAsFactors=FALSE)
cat("vital status:\n"); print(table(clin$VITAL_STATUS, useNA="ifany"))
clin$event <- ifelse(tolower(clin$VITAL_STATUS)=="deceased", 1, ifelse(tolower(clin$VITAL_STATUS)=="living", 0, NA))
death_days <- suppressWarnings(as.numeric(clin$PATH_DIAG_TO_DEATH_DAYS))
last_days <- suppressWarnings(as.numeric(clin$PATH_DIAG_TO_LAST_CONTACT_DAYS))
clin$os_days <- ifelse(clin$event==1, death_days, last_days)
clin$OS_mon <- clin$os_days / 30.4375
clin$AGE <- suppressWarnings(as.numeric(clin$AGE)); clin$SEX <- factor(clin$SEX)
cat("survival time summary:\n"); print(summary(clin$OS_mon)); print(table(clin$event, useNA="ifany"))
core <- c("KIF20A","TIMP1","CAPG","STEAP3","GALNT14","GLS2")
allg <- c("HOTAIR",core,"SLC7A11","GPX4","ACSL4","FTH1","HMOX1","SLC40A1","FTL","TFRC")
prot <- subset(long, profile=="gbm_cptac_2021_protein_quantification" & symbol %in% allg)
mrna <- subset(long, profile=="gbm_cptac_2021_mrna" & symbol %in% allg)
matfun <- function(d, log2rna=TRUE) {
  w <- reshape(d[,c("sampleId","symbol","value")], idvar="sampleId", timevar="symbol", direction="wide")
  names(w) <- sub("^value\\.","",names(w))
  rownames(w) <- w$sampleId; w$sampleId <- NULL
  if(log2rna) w <- log2(as.matrix(w)+1) else w <- as.matrix(w)
  w
}
P <- matfun(prot, log2rna=FALSE); M <- matfun(mrna, log2rna=TRUE)
cat("protein matrix:",dim(P)," mRNA matrix:",dim(M),"\n")
# align to clinical
common <- intersect(rownames(P), clin$patientId)
# correlation protein-mRNA
cors <- do.call(rbind, lapply(intersect(colnames(P),colnames(M)), function(g){
  ok <- intersect(rownames(P), rownames(M))
  x <- P[ok,g]; y <- M[ok,g]; keep <- is.finite(x)&is.finite(y)
  ct <- suppressWarnings(cor.test(x[keep], y[keep], method="spearman"))
  data.frame(gene=g,n_protein=length(x[is.finite(x)]),n_pair=sum(keep),spearman_rho=unname(ct$estimate),P=ct$p.value)
}))
cors <- cors[order(match(cors$gene, allg)),]
cors$P_adj_BH <- p.adjust(cors$P, method="BH")
write.csv(cors, "results/tables/cptac_genes_protein_mrna_correlation.csv", row.names=FALSE)
# survival per protein and mRNA
m <- readRDS("results/model/cox_model.rds"); b6 <- setNames(m$beta, m$genes)
surv_res <- list(); scores <- data.frame(patientId=clin$patientId, OS_mon=clin$OS_mon, event=clin$event, AGE=clin$AGE, SEX=clin$SEX)
for (g in allg) {
  for (mod in c("protein","mRNA")) {
    mat <- if(mod=="protein") P else M
    if(!g %in% colnames(mat)) next
    z <- as.numeric(scale(mat[,g])); names(z) <- rownames(mat)
    df <- data.frame(patientId=names(z), z=z)
    df <- merge(df, clin[,c("patientId","OS_mon","event","AGE","SEX")], by="patientId")
    d <- df[is.finite(df$OS_mon)&df$OS_mon>0&is.finite(df$z)&!is.na(df$event),]
    if(nrow(d)<20) next
    fit <- coxph(Surv(OS_mon,event)~z,data=d)
    s <- summary(fit)
    surv_res[[paste(g,mod,sep="_")]] <- data.frame(gene=g,type=mod,n=nrow(d),events=sum(d$event),
      HR=exp(coef(fit))[1],lower=s$conf.int[1,3],upper=s$conf.int[1,4],P=s$coefficients[1,5],cindex=as.numeric(s$concordance[1]))
    if(g %in% core) scores[[paste0(mod,"_z_",g)]] <- z[match(scores$patientId,names(z))]
  }
}
sr <- do.call(rbind,surv_res); sr$P_adj_BH <- p.adjust(sr$P, method="BH")
write.csv(sr, "results/tables/cptac_genes_survival_univariable.csv", row.names=FALSE)
cat("\nSurvival protein results:\n"); print(sr[sr$type=="protein",], row.names=FALSE)
cat("\nCorrelation:\n"); print(cors, row.names=FALSE)
# risk score (mRNA 6-gene, cohort-wise z score with frozen beta) and protein proxy (5 proteins: all core except HOTAIR/GALNT14)
# risk scores: 6-gene mRNA (needs HOTAIR), 5-gene mRNA (no HOTAIR), protein proxy (5 proteins)
risk_m <- rep(NA_real_, nrow(M)); names(risk_m) <- rownames(M)
ok_m <- complete.cases(M[,m$genes])
Z_m <- scale(M[ok_m,m$genes,drop=FALSE]); risk_m[ok_m] <- as.numeric(Z_m %*% b6)
g5 <- setdiff(m$genes,"HOTAIR")
Z_m5 <- scale(M[,g5]); risk_m5 <- as.numeric(Z_m5 %*% b6[g5]); names(risk_m5) <- rownames(M)
prot_genes <- intersect(c("KIF20A","TIMP1","CAPG","STEAP3","GLS2"), m$genes) # final model has no STEAP3
ok_p <- complete.cases(P[,prot_genes]); risk_p <- rep(NA_real_,nrow(P)); names(risk_p) <- rownames(P)
Z_p <- scale(P[ok_p,prot_genes,drop=FALSE]); risk_p[ok_p] <- as.numeric(Z_p %*% b6[prot_genes])
sc <- data.frame(patientId=clin$patientId, OS_mon=clin$OS_mon, event=clin$event, risk_mRNA6=NA, risk_mRNA5=NA, risk_protein4=NA, AGE=clin$AGE, SEX=clin$SEX)
sc$risk_mRNA6[match(names(risk_m), sc$patientId)] <- risk_m
sc$risk_mRNA5[match(names(risk_m5), sc$patientId)] <- risk_m5
sc$risk_protein4[match(names(risk_p), sc$patientId)] <- risk_p
for (var in c("risk_mRNA6","risk_mRNA5","risk_protein4")) {
  d <- sc[is.finite(sc[[var]]) & is.finite(sc$OS_mon) & sc$OS_mon>0 & !is.na(sc$event),]
  fit <- coxph(Surv(OS_mon,event)~d[[var]], data=d)
  s <- summary(fit)
  cat("\n",var,": n=",nrow(d)," events=",sum(d$event)," HR/SD=",exp(coef(fit))[1]," (",s$conf.int[1,3],"-",s$conf.int[1,4],") P=",s$coefficients[1,5]," C=",as.numeric(s$concordance[1]),"\n",sep="")
  fitm <- coxph(Surv(OS_mon,event)~d[[var]]+AGE+SEX, data=d); sm <- summary(fitm)
  cat(" adjusted age/sex HR/SD=",exp(coef(fitm))[1]," P=",sm$coefficients[1,5],"\n",sep="")
}
# save risk summary
rs <- do.call(rbind, lapply(c("risk_mRNA6","risk_mRNA5","risk_protein4"), function(var){
  d <- sc[is.finite(sc[[var]]) & is.finite(sc$OS_mon) & sc$OS_mon>0 & !is.na(sc$event),]
  fit <- coxph(Surv(OS_mon,event)~d[[var]], data=d); s <- summary(fit)
  fit2 <- coxph(Surv(OS_mon,event)~d[[var]]+AGE+SEX, data=d); s2 <- summary(fit2)
  data.frame(score=var,n=nrow(d),events=sum(d$event),HR_per_SD=exp(coef(fit))[1],lower=s$conf.int[1,3],upper=s$conf.int[1,4],P=s$coefficients[1,5],cindex=as.numeric(s$concordance[1]),adj_HR=exp(coef(fit2))[1],adj_P=s2$coefficients[1,5])
}))
write.csv(rs,"results/tables/cptac_risk_score_validation.csv",row.names=FALSE); print(rs)
write.csv(sc,"results/tables/cptac_risk_scores.csv",row.names=FALSE)
# plots
# scatter facet core 6 protein vs mRNA (paired samples)
longc <- do.call(rbind, lapply(core, function(g){
  if(!g %in% colnames(P)||!g %in% colnames(M)) return(NULL)
  ok <- intersect(rownames(P), rownames(M)); data.frame(gene=g, protein=P[ok,g], mRNA=M[ok,g], rho=cors$spearman_rho[cors$gene==g], P=cors$P[cors$gene==g])
}))
longc$label <- sprintf("%s (n=%d, rho=%.2f)", longc$gene, ave(is.finite(longc$protein), longc$gene, FUN=sum), longc$rho)
longc$label <- factor(longc$label, levels=unique(longc$label))
p1 <- ggplot(longc, aes(mRNA, protein)) + geom_point(size=0.8, alpha=0.6, color="#2E86C1") + geom_smooth(method="lm", se=FALSE, linewidth=0.5, color="#C0392B") + facet_wrap(~label, scales="free") + theme_bw(base_size=9) + labs(x="log2 mRNA (FPKM-UQ + 1)", y="Protein abundance (log2 ratio)", title="CPTAC GBM: core-gene mRNA vs protein")
ggsave("results/figures/CPTAC_core_protein_mRNA_correlation.pdf", p1, width=7, height=4.4)
ggsave("results/figures/CPTAC_core_protein_mRNA_correlation.png", p1, width=7, height=4.4, dpi=200)
# forest protein/mRNA HR for core genes
sp <- sr[sr$gene %in% core,]; sp$type <- factor(sp$type, levels=c("protein","mRNA"))
p2 <- ggplot(sp, aes(x=HR, y=reorder(paste0(gene," (",type,")"), HR), colour=type)) + geom_point(size=2) + geom_errorbarh(aes(xmin=lower,xmax=upper),height=0.2) + geom_vline(xintercept=1,linetype=2) + scale_x_log10() + theme_bw(base_size=9) + labs(x="HR per SD (95% CI)", y=NULL, title="CPTAC GBM: single-gene survival association")
ggsave("results/figures/CPTAC_core_survival_forest.pdf", p2, width=6.5, height=4)
ggsave("results/figures/CPTAC_core_survival_forest.png", p2, width=6.5, height=4, dpi=200)
# distribution protein
p3 <- ggplot(subset(prot, symbol %in% allg), aes(x=value, y=reorder(symbol,value,median), fill=symbol)) + geom_violin(scale="width", alpha=0.7, trim=TRUE) + geom_boxplot(width=0.15, outlier.size=0.3, fill="white") + theme_bw(base_size=9) + theme(legend.position="none") + labs(x="Protein abundance (log2 ratio)", y=NULL, title="CPTAC GBM protein abundance")
ggsave("results/figures/CPTAC_protein_distribution.pdf", p3, width=6, height=4)
ggsave("results/figures/CPTAC_protein_distribution.png", p3, width=6, height=4, dpi=200)
