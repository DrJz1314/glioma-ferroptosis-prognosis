# ============================================================
# 02_qc_chip.R
# 用途：把下载好的芯片数据整理成“基因 × 样本”的表达矩阵，并做质量检查
# 前置：01_download_geo.R 已成功（data/raw/GSE4290.rds 存在）
# 产物：data/processed/GSE4290_expr.rds（基因级矩阵）
#       results/figures/QC_GSE4290_boxplot.png、QC_GSE4290_pca.png
#       results/tables/GSE4290_probe2gene.csv（探针折叠记录）
# ============================================================

suppressPackageStartupMessages({
  library(Biobase)
})
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables",  showWarnings = FALSE, recursive = TRUE)

say <- function(...) cat(paste0(...), "\n")

# ---------- 1. 读入 ----------
f <- "data/raw/GSE4290.rds"
if (!file.exists(f)) stop("找不到 ", f, "，请先运行 01_download_geo.R")
es <- readRDS(f)
e  <- Biobase::exprs(es)
p  <- Biobase::pData(es)
say("原始维度：", nrow(e), " 探针 × ", ncol(e), " 样本")

# ---------- 2. 判断是否需要 log2 转换 ----------
# 芯片原始信号常为 0~65535 的线性值，取 log2 后才近似正态
qx <- stats::quantile(e, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE)
say("表达值分位数：", paste(round(qx, 1), collapse = " | "))
need_log <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)
if (need_log) { e[e <= 0] <- NA; e <- log2(e); say("已做 log2 转换") } else say("数据已是 log2 尺度，无需转换")

# ---------- 3. 探针 → 基因（同基因多探针取平均表达最高者） ----------
# 优先用芯片注释表里的 Symbol 列；没有则用注释包
probe2gene <- function(es, e) {
  fd <- Biobase::fData(es)
  cand <- grep("^(Gene ?[Ss]ymbol|Symbol|GENE_SYMBOL|gene_assignment)$", colnames(fd), value = TRUE)
  sym <- NULL
  if (length(cand) > 0) {
    sym <- as.character(fd[[cand[1]]])
    # Affymetrix 的 gene_assignment 形如 "NM_001||ABC||..."，提取第二段
    if (any(grepl("\\|\\|", sym), na.rm = TRUE)) {
      sym <- vapply(strsplit(sym, " ?/// ?| \\|\\| "), function(x) if (length(x) >= 2) x[2] else NA_character_, character(1))
    }
  }
  if (is.null(sym) || all(is.na(sym))) {
    pl <- unique(p[["platform_id"]])[1]
    say("注释表无 Symbol 列，改用注释包（平台 ", pl, "）")
    if (pl == "GPL570" && requireNamespace("hgu133plus2.db", quietly = TRUE)) {
      suppressPackageStartupMessages(library(hgu133plus2.db))
      sym <- AnnotationDbi::mapIds(hgu133plus2.db, keys = rownames(e), keytype = "PROBEID",
                                   column = "SYMBOL", multiVals = "first")
    } else if (pl == "GPL96" && requireNamespace("hgu133a.db", quietly = TRUE)) {
      suppressPackageStartupMessages(library(hgu133a.db))
      sym <- AnnotationDbi::mapIds(hgu133a.db, keys = rownames(e), keytype = "PROBEID",
                                   column = "SYMBOL", multiVals = "first")
    } else {
      stop("无法自动注释该平台，请把平台号告诉助手，我来补注释代码")
    }
  }
  data.frame(probe = rownames(e), symbol = sym, stringsAsFactors = FALSE)
}

map <- probe2gene(es, e)
keep <- !is.na(map$symbol) & map$symbol != ""
say("可注释探针：", sum(keep), " / ", nrow(map), "（", round(100*mean(keep), 1), "%）")
map <- map[keep, ]; e2 <- e[keep, ]

# maxMean：同一基因的多个探针，保留平均表达最高的那个探针
ord <- order(map$symbol, -rowMeans(e2, na.rm = TRUE))
map <- map[ord, ]; e2 <- e2[ord, ]
dup <- duplicated(map$symbol)
say("多探针基因折叠掉：", sum(dup), " 个探针")
map <- map[!dup, ]; e2 <- e2[!dup, ]
rownames(e2) <- map$symbol

write.csv(map, "results/tables/GSE4290_probe2gene.csv", row.names = FALSE)
saveRDS(e2, "data/processed/GSE4290_expr.rds")
say("基因级矩阵：", nrow(e2), " 基因 × ", ncol(e2), " 样本 → data/processed/GSE4290_expr.rds")

# ---------- 4. 质量检查图 ----------
# 4.1 箱线图：每个样本的中位数应大致齐平
png("results/figures/QC_GSE4290_boxplot.png", width = 1600, height = 800, res = 150)
boxplot(e2, outline = FALSE, las = 2, cex.axis = 0.4, xaxt = "n",
        main = "GSE4290 expression distribution (n = 180)", ylab = "log2 expression",
        xlab = "Samples (ordered by array; individual labels omitted)")
dev.off()

# 4.2 PCA：肿瘤与正常应分成两簇
vars <- apply(e2, 1, stats::var, na.rm = TRUE)
top  <- order(vars, decreasing = TRUE)[1:min(3000, length(vars))]
pca  <- prcomp(t(e2[top, ]), scale. = TRUE)
pv   <- round(100 * summary(pca)$importance[2, 1:2], 1)

# 分组优先读 02b 生成的注释表（GSE4290 的分组信息藏在 source_name 与诊断字段里，
# 只靠 grep source_name 会把 23 例癫痫对照和 4 例未分级样本漏掉）
grp <- rep("unknown", ncol(e2))
pheno_file <- "data/processed/GSE4290_pheno.csv"
if (file.exists(pheno_file)) {
  ph  <- utils::read.csv(pheno_file, stringsAsFactors = FALSE)
  idx <- match(colnames(e2), ph$sample)
  grp <- ifelse(is.na(idx), "unknown", ph$group[idx])
} else {
  src <- grep("source_name_ch1|characteristics_ch1", colnames(p), value = TRUE)[1]
  if (!is.na(src)) {
    v <- tolower(as.character(p[[src]]))
    grp[grepl("non.?tumor|normal|control", v)] <- "Normal"
    grp[grepl("glioma|tumor|glioblastoma|astrocytoma|oligodendroglioma", v)] <- "Glioma"
  }
}
say("分组统计：", paste(names(table(grp)), table(grp), sep = "=", collapse = ", "))
col <- ifelse(grp == "Glioma", "#C0392B", ifelse(grp == "Normal", "#2E86C1", "grey60"))

png("results/figures/QC_GSE4290_pca.png", width = 1400, height = 1100, res = 150)
plot(pca$x[, 1], pca$x[, 2], pch = 19, col = col, cex = 1.1,
     xlab = paste0("PC1 (", pv[1], "%)"), ylab = paste0("PC2 (", pv[2], "%)"),
     main = "GSE4290 PCA")
legend("topright", legend = unique(grp), col = unique(col), pch = 19, bty = "n")
dev.off()

# ---------- 5. 验收 ----------
say("")
say("---- 验收 ----")
say("1) 箱线图中位数是否齐平？若某个样本明显偏低/偏高，需要剔除。")
say("2) PCA 图中 Glioma 与 Normal 是否分开？若完全混在一起，说明分组或数据有问题。")
say("3) 图已存到 results/figures/，用 RStudio 右下角 Plots 或 Finder 打开查看。")
say("下一步：运行 scripts/03_deg_limma.R")
