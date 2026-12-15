# ============================================================
# 12a_prep_validation.R
# 用途：把 4 个外部验证队列整理成统一格式（表达矩阵 + 生存），供 12_validation.R 直接套模型
# 队列：CGGA mRNAseq_325、CGGA mRNAseq_693、GSE13041(GPL96)、GSE83300(GPL6480)
# 产物：data/processed/val_<队列>.rds（list(expr=矩阵, clin=数据框)）+ results/logs/val_prep_log.txt
# ============================================================

suppressPackageStartupMessages({ library(Biobase); library(data.table) })
say <- function(...) cat(paste0(...), "\n")
dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)

# ---------- CGGA（两个队列同一套解析逻辑） ----------
prep_cgga <- function(expr_file, clin_file) {
  e <- data.table::fread(expr_file, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE)
  rn <- e[[1]]; e <- as.matrix(e[, -1, drop = FALSE]); rownames(e) <- rn
  e <- log2(e + 1)                                # CGGA 是 RSEM 原始值，取 log2
  c0 <- data.table::fread(clin_file, sep = "\t", header = TRUE, data.table = FALSE,
                          check.names = FALSE, na.strings = c("", "NA"))
  names(c0)[grep("Censor", names(c0))] <- "status"
  c0 <- c0[, c("CGGA_ID", "PRS_type", "Grade", "Age", "OS", "status",
               "IDH_mutation_status", "1p19q_codeletion_status", "MGMTp_methylation_status")]
  c0$OS_mon <- suppressWarnings(as.numeric(c0$OS)) / 30.44
  c0$status <- suppressWarnings(as.numeric(c0$status))
  # 只要原发、有生存信息、表达矩阵里有对应样本
  c0 <- c0[c0$PRS_type %in% c("Primary", "primary"), ]
  c0 <- c0[!is.na(c0$OS_mon) & !is.na(c0$status) & c0$OS_mon > 0, ]
  common <- intersect(c0$CGGA_ID, colnames(e))
  c0 <- c0[match(common, c0$CGGA_ID), ]
  list(expr = e[, common, drop = FALSE], clin = c0)
}

for (q in c(325, 693)) {
  x <- prep_cgga(sprintf("data/raw/CGGA.mRNAseq_%d.RSEM-genes.20200506.txt", q),
                 sprintf("data/raw/CGGA.mRNAseq_%d_clinical.20200506.txt", q))
  saveRDS(x, sprintf("data/processed/val_CGGA%d.rds", q))
  say(sprintf("CGGA_%d：%d 基因 × %d 例，事件 %d，中位 OS %.1f 月", q, nrow(x$expr), ncol(x$expr),
              sum(x$clin$status == 1), median(x$clin$OS_mon)))
}

# ---------- GSE13041（GPL96 芯片，探针要转 symbol） ----------
es <- readRDS("data/raw/GSE13041.rds")
pd <- pData(es)
clin <- data.frame(
  sample = rownames(pd),
  OS_mon = suppressWarnings(as.numeric(pd[["tts(days):ch1"]])) / 30.44,
  status = ifelse(grepl("dead|deceased", pd[["vital status:ch1"]], ignore.case = TRUE), 1,
           ifelse(grepl("alive|living", pd[["vital status:ch1"]], ignore.case = TRUE), 0, NA)),
  age = suppressWarnings(as.numeric(pd[["age(years):ch1"]])),
  sex = pd[["gender:ch1"]],
  stringsAsFactors = FALSE
)
clin <- clin[!is.na(clin$OS_mon) & !is.na(clin$status) & clin$OS_mon > 0, ]
e <- exprs(es)[, clin$sample, drop = FALSE]
say("GSE13041：", nrow(e), " 探针 × ", ncol(e), " 例，事件 ", sum(clin$status == 1),
    "，中位 OS ", round(median(clin$OS_mon), 1), " 月")

# 用 GPL96 SOFT 里的 "Gene Symbol" 把探针映射成 symbol
# 这个 GPL96 文件是 GEOquery 导出的文本（不是标准 SOFT），注释在 !platform_table 段里，
# 表头是 ID / Gene Symbol 等列的制表符表格，按行解析
raw <- readLines("data/raw/GPL96.soft.gz", warn = FALSE)
i0 <- grep("^!platform_table_begin", raw); i1 <- grep("^!platform_table_end", raw)
say("GPL96 注释表位置：", i0, "–", i1)
hdr <- strsplit(raw[i0 + 1], "\t")[[1]]
j_sym <- which(hdr == "Gene Symbol")
say("Gene Symbol 列号：", j_sym)
body <- raw[(i0 + 2):(i1 - 1)]
sp <- strsplit(body, "\t")
map <- data.frame(probe = sub("/.*$", "", sapply(sp, `[`, 1)),
                  symbol = sapply(sp, function(z) if (length(z) >= j_sym) z[j_sym] else NA),
                  stringsAsFactors = FALSE)
map$symbol <- trimws(sub("///.*$", "", map$symbol))
map <- map[!is.na(map$symbol) & map$symbol != "" & map$symbol != "---", ]
say("GPL96 映射表：", nrow(map), " 探针 → ", length(unique(map$symbol)), " 基因")

collapse <- function(e, map) {
  m <- merge(map, data.frame(probe = rownames(e), e, check.names = FALSE), by = "probe")
  m <- m[order(m$symbol, -apply(m[, -c(1, 2), drop = FALSE], 1, var)), ]
  m <- m[!duplicated(m$symbol), ]
  out <- as.matrix(m[, -c(1, 2), drop = FALSE]); rownames(out) <- m$symbol
  out
}
e <- collapse(e, map)
say("GSE13041 折叠后：", nrow(e), " 基因 × ", ncol(e), " 例")
saveRDS(list(expr = e, clin = clin), "data/processed/val_GSE13041.rds")

# ---------- GSE83300（GPL6480 Agilent，fData 自带 symbol） ----------
es2 <- readRDS("data/raw/GSE83300.rds")
pd2 <- pData(es2)
clin2 <- data.frame(
  sample = rownames(pd2),
  OS_mon = suppressWarnings(as.numeric(pd2[["overall survival (months):ch1"]])),
  status = suppressWarnings(as.numeric(pd2[["events (dead = 1):ch1"]])),
  age = suppressWarnings(as.numeric(pd2[["age:ch1"]])),
  sex = pd2[["gender:ch1"]],
  stringsAsFactors = FALSE
)
clin2 <- clin2[!is.na(clin2$OS_mon) & !is.na(clin2$status) & clin2$OS_mon > 0, ]
e2 <- exprs(es2)[, clin2$sample, drop = FALSE]
fd <- fData(es2)
map2 <- data.frame(probe = rownames(fd), symbol = trimws(fd$GENE_SYMBOL), stringsAsFactors = FALSE)
map2 <- map2[!is.na(map2$symbol) & map2$symbol != "", ]
e2 <- collapse(e2, map2)
say("GSE83300 折叠后：", nrow(e2), " 基因 × ", ncol(e2), " 例，事件 ", sum(clin2$status == 1),
    "，中位 OS ", round(median(clin2$OS_mon), 1), " 月")
saveRDS(list(expr = e2, clin = clin2), "data/processed/val_GSE83300.rds")

say("")
say("下一步：Rscript scripts/12_validation.R")
