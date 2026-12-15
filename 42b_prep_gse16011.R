# ============================================================
# 42b_prep_gse16011.R
# 用途：把 GSE16011 的 BrainArray Entrez 探针表达矩阵映射为 gene symbol，
#      并与 scripts/42_gse16011_survival.py 解析出的补充表 OS 合并，
#      产出与外部队列一致的 list(expr, clin) 对象 val_GSE16011.rds
# ============================================================
suppressPackageStartupMessages({
  library(Biobase); library(org.Hs.eg.db); library(AnnotationDbi)
})
say <- function(...) cat(paste0(...), "\n")
x <- readRDS("data/raw/GSE16011.rds")
e <- exprs(x)
ids <- sub("_at$", "", rownames(e))
sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = ids, keytype = "ENTREZID",
                             column = "SYMBOL", multiVals = "first")
keep <- !is.na(sym) & sym != ""
e <- e[keep, , drop = FALSE]; sym <- sym[keep]
# 同一 symbol 多探针：保留平均表达最高者
ord <- order(sym, -rowMeans(e, na.rm = TRUE))
e <- e[ord, , drop = FALSE]; sym <- sym[ord]
dup <- duplicated(sym)
e <- e[!dup, , drop = FALSE]; rownames(e) <- sym[!dup]
say("GSE16011 基因级矩阵：", nrow(e), " 基因 × ", ncol(e), " 样本")

cl <- read.csv("data/processed/GSE16011_clinical.csv", stringsAsFactors = FALSE,
               na.strings = c("", "NA"))
cl <- cl[!is.na(cl$os_months) & cl$os_months > 0 & cl$geo_accession %in% colnames(e), ]
e <- e[, cl$geo_accession, drop = FALSE]
clin <- data.frame(sample = cl$geo_accession,
                   OS_mon = cl$os_months,
                   status = as.integer(cl$os_event),
                   grade = cl$grade,
                   histology = cl$histology,
                   database_number = cl$database_number,
                   stringsAsFactors = FALSE)
say("可分析：", nrow(clin), " 例，事件 ", sum(clin$status), "，分级：",
    paste(names(table(clin$grade)), table(clin$grade), sep = "=", collapse = ", "))
saveRDS(list(expr = e, clin = clin), "data/processed/val_GSE16011.rds")
write.csv(clin, "results/tables/GSE16011_clinical_analysis.csv", row.names = FALSE)
say("written data/processed/val_GSE16011.rds")
