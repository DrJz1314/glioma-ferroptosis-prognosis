suppressPackageStartupMessages(library(survival))
sc <- read.csv("results/tables/cptac_risk_scores.csv", stringsAsFactors=FALSE)
for (var in c("risk_mRNA6","risk_mRNA5","risk_protein4")) {
  d <- sc[is.finite(sc[[var]]) & is.finite(sc$OS_mon) & sc$OS_mon>0 & !is.na(sc$event),]
  d$group <- factor(ifelse(d[[var]] > median(d[[var]]), "High","Low"), levels=c("Low","High"))
  fit <- survfit(Surv(OS_mon,event) ~ group, data=d)
  lr <- survdiff(Surv(OS_mon,event) ~ group, data=d)
  p <- 1 - pchisq(lr$chisq, 1)
  mk <- function(fn, pdf=FALSE) {
    if(pdf) pdf(fn, width=5.6, height=4.6) else png(fn, width=1400, height=1150, res=200)
    par(mar=c(4.2,4.2,2.8,1.2))
    plot(fit, col=c("#2E86C1","#C0392B"), lwd=2, mark.time=TRUE, xlab="Time (months)", ylab="Overall survival", main=sprintf("CPTAC GBM: %s (n=%d)", var, nrow(d)))
    legend("topright", legend=c("Low","High"), col=c("#2E86C1","#C0392B"), lwd=2, bty="n")
    legend("left", legend=sprintf("log-rank P = %.4g", p), bty="n", text.font=1, cex=0.9)
    if(pdf) dev.off() else dev.off()
  }
  mk(sprintf("results/figures/CPTAC_risk_KM_%s.pdf", var), TRUE)
  mk(sprintf("results/figures/CPTAC_risk_KM_%s.png", var), FALSE)
  cat(var, nrow(d), "P=", p, "\n")
}
