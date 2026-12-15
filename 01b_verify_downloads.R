# ============================================================
# 01b_verify_downloads.R
# 用途：第 1 周“数据到手”这一步的验收——把每个文件的真实样本数、基因数、
#       关键临床字段打印出来，与方案 Table 1 对照。
# 用法：Rscript scripts/01b_verify_downloads.R  或 RStudio 里全选运行
# 产物：results/logs/data_inventory.csv（文件清单 + 维度）
# ============================================================

suppressPackageStartupMessages({library(Biobase)})
lib <- file.path(getwd(), "Rlibs"); if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))

dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)
inv <- data.frame(file = character(), rows = integer(), cols = integer(), note = character())

add <- function(f, rows, cols, note = "") {
  inv <<- rbind(inv, data.frame(file = f, rows = rows, cols = cols, note = note))
  cat(sprintf("%-38s %6d x %6d  %s\n", f, rows, cols, note))
}

cat("================ GEO 芯片队列 ================\n")
for (id in c("GSE4290", "GSE50161", "GSE16011", "GSE13041", "GSE83300")) {
  f <- file.path("data/raw", paste0(id, ".rds"))
  if (!file.exists(f)) { cat(sprintf("%-38s 缺失\n", f)); next }
  es <- readRDS(f)
  e <- Biobase::exprs(es); p <- Biobase::pData(es)
  add(paste0(id, ".rds"), nrow(e), ncol(e), paste0("平台 ", paste(unique(p$platform_id), collapse = "/")))
}

cat("\n================ TCGA（UCSC Xena） ================\n")
for (f in c("data/raw/tcga_gbm_fpkm.tsv.gz", "data/raw/tcga_lgg_fpkm.tsv.gz")) {
  if (!file.exists(f)) { cat(f, "缺失\n"); next }
  d <- data.table::fread(f, nrows = Inf, showProgress = FALSE)
  add(basename(f), nrow(d), ncol(d) - 1, "行=基因(Ensembl)，列=样本")
}
cat("\n临床表关键字段检查：\n")
for (f in c("data/raw/tcga_gbm_clinical.txt", "data/raw/tcga_lgg_clinical.txt")) {
  if (!file.exists(f)) { cat(f, "缺失\n"); next }
  cl <- data.table::fread(f, showProgress = FALSE)
  has <- intersect(c("vital_status", "days_to_death", "days_to_last_followup",
                     "age_at_initial_pathologic_diagnosis", "neoplasm_histologic_grade",
                     "histological_type"), colnames(cl))
  cat(sprintf("  %s: %d 行；生存相关字段: %s\n", basename(f), nrow(cl), paste(has, collapse = ", ")))
  add(basename(f), nrow(cl), ncol(cl),
      paste0("有生存字段: ", any(grepl("vital_status", has)) && any(grepl("days_to", has))))
}

cat("\n================ CGGA ================\n")
cg <- list(
  c("data/raw/CGGA.mRNAseq_325.RSEM-genes.20200506.txt", "data/raw/CGGA.mRNAseq_325_clinical.20200506.txt"),
  c("data/raw/CGGA.mRNAseq_693.RSEM-genes.20200506.txt", "data/raw/CGGA.mRNAseq_693_clinical.20200506.txt")
)
for (x in cg) {
  if (!file.exists(x[1])) { cat(x[1], "缺失\n"); next }
  e <- data.table::fread(x[1], showProgress = FALSE)
  add(basename(x[1]), nrow(e), ncol(e) - 1, "行=基因，列=样本(FPKM)")
  if (file.exists(x[2])) {
    cl <- data.table::fread(x[2], showProgress = FALSE)
    cat(sprintf("  %s: %d 行；字段样例: %s\n", basename(x[2]), nrow(cl),
                paste(head(colnames(cl), 8), collapse = ", ")))
    add(basename(x[2]), nrow(cl), ncol(cl))
  }
}

cat("\n================ GSE147352（RNA-seq 补充文件） ================\n")
f <- "data/raw/GSE147352/GSE147352_DESeq_normalized_counts.csv.gz"
if (file.exists(f)) {
  d <- data.table::fread(f, showProgress = FALSE)
  add(basename(f), nrow(d), ncol(d) - 1, "标准化 counts，行=基因")
}

cat("\n================ FerrDb 铁死亡基因集 ================\n")
f <- "data/metadata/ferrdb_gene_set.csv"
if (file.exists(f)) {
  g <- data.table::fread(f, showProgress = FALSE)
  add(basename(f), nrow(g), ncol(g), paste0("唯一基因；含 ",
      sum(grepl("driver", g$Role)), " driver / ",
      sum(grepl("suppressor", g$Role)), " suppressor / ",
      sum(grepl("marker", g$Role)), " marker"))
}

data.table::fwrite(inv, "results/logs/data_inventory.csv")
cat("\n清单已写入：results/logs/data_inventory.csv\n")
cat("\n提醒：与方案 Table 1 的预期样本数逐个对照，不一致的记到 README 里。\n")
