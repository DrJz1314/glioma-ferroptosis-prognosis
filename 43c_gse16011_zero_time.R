# 43c_gse16011_zero_time.R
# GSE16011 主分析排除 0 月生存（database number 406, Dead, 0.00 years）；
# 敏感性分析：按最小阳性随访时间的 0.5 倍（0.12 月）替换 0，重新验证 5-gene 模型。
# 产物：results/tables/validation_GSE16011_zero_sensitivity.csv
suppressPackageStartupMessages({
  library(survival); library(timeROC); library(Biobase)
  library(org.Hs.eg.db); library(AnnotationDbi)
})
say <- function(...) cat(paste0(...), "\n")
x <- readRDS("data/raw/GSE16011.rds")
e <- exprs(x)
ids <- sub("_at$", "", rownames(e))
sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = ids, keytype = "ENTREZID",
                             column = "SYMBOL", multiVals = "first")
keep <- !is.na(sym) & sym != ""
e <- e[keep, , drop = FALSE]; sym <- sym[keep]
ord <- order(sym, -rowMeans(e, na.rm = TRUE))
e <- e[ord, , drop = FALSE]; sym <- sym[ord]
dup <- duplicated(sym)
e <- e[!dup, , drop = FALSE]; rownames(e) <- sym[!dup]
cl <- read.csv("data/processed/GSE16011_clinical.csv", stringsAsFactors = FALSE,
               na.strings = c("", "NA"))
cl <- cl[!is.na(cl$os_months) & cl$geo_accession %in% colnames(e), ]
cl <- cl[cl$os_months >= 0, ]
min_pos <- min(cl$os_months[cl$os_months > 0])
zero_id <- cl$geo_accession[cl$os_months == 0]
say("最小阳性随访 = ", min_pos, " 月；0 月样本 = ", paste(zero_id, collapse = ","),
    "；替换值 = ", 0.5 * min_pos, " 月")
cl_zero <- cl
cl_zero$os_months[cl_zero$os_months == 0] <- 0.5 * min_pos
m <- readRDS("results/model/cox_model.rds")
g5 <- setdiff(m$genes, "HOTAIR")
beta <- setNames(m$beta, m$genes)
b5 <- beta[g5]
tc <- readRDS("data/processed/tcga_expr.rds")
z <- as.matrix(tc[g5, , drop = FALSE])
z <- sweep(sweep(z, 1, m$mu[g5], "-"), 1, m$sds[g5], "/")
cut5 <- median(as.numeric(colSums(b5 * z, na.rm = TRUE)))
run <- function(clin, label) {
  e2 <- e[, clin$geo_accession, drop = FALSE]
  zz <- as.matrix(e2[g5, , drop = FALSE])
  zz <- t(scale(t(zz)))
  risk <- as.numeric(colSums(b5 * zz, na.rm = TRUE))
  d <- data.frame(OS_mon = clin$os_months, status = as.integer(clin$os_event), risk = risk)
  d <- d[is.finite(d$OS_mon) & is.finite(d$risk) & !is.na(d$status), ]
  fit <- coxph(Surv(OS_mon, status) ~ risk, data = d)
  ci <- as.numeric(summary(fit)$concordance[1])
  hr <- summary(fit)$conf.int
  times <- c(12, 36, 60); times <- times[times < max(d$OS_mon) * 0.9]
  r <- timeROC(T = d$OS_mon, delta = d$status, marker = d$risk, cause = 1, times = times)
  auc <- as.numeric(r$AUC)
  say(label, ": n=", nrow(d), " events=", sum(d$status),
      " C=", round(ci, 3), " HR/SD=", round(hr[1], 2),
      " AUC=", paste(round(auc, 3), collapse = "/"))
  data.frame(scenario = label, n = nrow(d), events = sum(d$status), cindex = ci,
             HR_per_SD = hr[1], lower = hr[3], upper = hr[4],
             AUC_12m = if (12 %in% times) auc[times == 12] else NA,
             AUC_36m = if (36 %in% times) auc[times == 36] else NA,
             AUC_60m = if (60 %in% times) auc[times == 60] else NA,
             cutoff = cut5, zero_replacement_months = if (label == "exclude_zero") 0 else 0.5 * min_pos,
             stringsAsFactors = FALSE)
}
out <- rbind(run(cl[cl$os_months > 0, ], "exclude_zero"),
             run(cl_zero, "include_zero_replaced"))
write.csv(out, "results/tables/validation_GSE16011_zero_sensitivity.csv", row.names = FALSE)
say("written results/tables/validation_GSE16011_zero_sensitivity.csv")
