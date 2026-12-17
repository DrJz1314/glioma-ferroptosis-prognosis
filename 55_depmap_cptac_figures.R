suppressPackageStartupMessages({library(ggplot2); library(survival); library(survminer)})
dir.create("results/figures",showWarnings=FALSE,recursive=TRUE)
# ---------- DepMap ----------
d <- read.csv("results/tables/depmap_core_dependency_summary.csv", stringsAsFactors=FALSE)
d <- subset(d, available=="True" & n_glioma>0)
d$label <- sprintf("%s (n=%d)", d$symbol, d$n_glioma)
d$class <- factor(ifelse(d$class=="core","Core gene","Ferroptosis marker"), levels=c("Core gene","Ferroptosis marker"))
d <- d[order(d$pct._0.5_glioma),]
d$label <- factor(d$label, levels=d$label)
p <- ggplot(d, aes(x=`pct._0.5_glioma`, y=label, fill=class)) + geom_col(width=0.65) + geom_text(aes(label=sprintf("%.0f%%", `pct._0.5_glioma`)), hjust=-0.2, size=2.8) + scale_fill_manual(values=c("Core gene"="#2E86C1","Ferroptosis marker"="#95A5A6")) + theme_bw(base_size=9) + labs(x="Glioma lines with gene effect < -0.5 (%)", y=NULL, fill=NULL, title="DepMap CRISPR dependency in diffuse glioma lines") + xlim(0,105)
ggsave("results/figures/DepMap_glioma_dependency.pdf", p, width=5.6, height=3.6)
ggsave("results/figures/DepMap_glioma_dependency.png", p, width=5.6, height=3.6, dpi=200)
# violin detail
gg <- read.csv("results/tables/depmap_diffuse_glioma_gene_effect.csv", check.names=FALSE)
core <- c("KIF20A","TIMP1","CAPG","STEAP3","GALNT14","GLS2","SLC7A11","GPX4","ACSL4","FTH1","HMOX1","SLC40A1","FTL","TFRC")
keep <- intersect(core, colnames(gg))
long <- do.call(rbind, lapply(keep, function(g) data.frame(gene=g, value=gg[[g]], class=ifelse(g %in% c("KIF20A","TIMP1","CAPG","STEAP3","GALNT14","GLS2"),"Core gene","Ferroptosis marker"))))
p2 <- ggplot(subset(long, is.finite(value)), aes(x=value, y=reorder(gene,value,median), fill=class)) + geom_violin(scale="width", alpha=0.65, trim=TRUE) + geom_boxplot(width=0.14, outlier.size=0.3, fill="white") + geom_vline(xintercept=0, linetype=2) + scale_fill_manual(values=c("Core gene"="#2E86C1","Ferroptosis marker"="#95A5A6")) + theme_bw(base_size=9) + labs(x="CRISPR gene effect (Chronos)", y=NULL, fill=NULL, title="DepMap gene effect in diffuse glioma lines")
ggsave("results/figures/DepMap_glioma_gene_effect_violin.pdf", p2, width=5.6, height=4.4)
ggsave("results/figures/DepMap_glioma_gene_effect_violin.png", p2, width=5.6, height=4.4, dpi=200)
# ---------- CPTAC KM ----------
sc <- read.csv("results/tables/cptac_risk_scores.csv", stringsAsFactors=FALSE)
for (var in c("risk_mRNA6","risk_mRNA5","risk_protein4")) {
 d2 <- sc[is.finite(sc[[var]]) & is.finite(sc$OS_mon) & sc$OS_mon>0 & !is.na(sc$event),]
 d2$group <- factor(ifelse(d2[[var]] > median(d2[[var]]), "High","Low"), levels=c("Low","High"))
 fit <- survfit(Surv(OS_mon,event)~group, data=d2)
 p3 <- ggsurvplot(fit, data=d2, pval=TRUE, risk.table=FALSE, palette=c("#2E86C1","#C0392B"), legend.labs=c("Low","High"), legend.title="Risk", xlab="Time (months)", ylab="Overall survival", title=sprintf("CPTAC GBM: %s (n=%d)", var, nrow(d2)), ggtheme=theme_bw(base_size=10))
 pdf(sprintf("results/figures/CPTAC_risk_KM_%s.pdf", var), width=5.6, height=4.6); print(p3); dev.off()
 png(sprintf("results/figures/CPTAC_risk_KM_%s.png", var), width=1400, height=1150, res=200); print(p3); dev.off()
 cat(var, nrow(d2), "logrank\n"); print(survdiff(Surv(OS_mon,event)~group, data=d2))
}
