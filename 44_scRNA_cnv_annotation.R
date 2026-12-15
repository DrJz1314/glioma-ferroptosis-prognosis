# ============================================================
# 44_scRNA_cnv_annotation.R
# 用途：回应 reviewer：marker-score 注释的恶性细胞缺少 CNV/非整倍体验证。
# 做法：基于 hg19 基因位置（org.Hs.eg.db CHRLOC），以非恶性细胞为参考，
#       计算每个细胞沿染色体的 smoothed expression residual（inferCNV 思路），
#       得到 per-cell CNV burden，并比较 marker-defined Malignant vs non-malignant；
#       同时按 CNV burden 分出 aneuploid-like 细胞，检验核心基因来源与铁死亡相关结论。
# 产出：results/tables/scRNA_cnv_scores.csv、scRNA_cnv_by_celltype.csv、
#       scRNA_cnv_core_validation.csv；figures/scRNA_CNV_burden.png
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(org.Hs.eg.db); library(AnnotationDbi)
  library(ggplot2); library(pheatmap)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

obj <- readRDS("data/processed/GSE84465_seurat.rds")
expr <- as.matrix(GetAssayData(obj, layer = "data"))
say("细胞 × 基因：", ncol(expr), " × ", nrow(expr))

ens <- AnnotationDbi::select(org.Hs.eg.db, keys = rownames(expr), keytype = "SYMBOL",
                             columns = c("ENTREZID", "CHRLOC", "CHRLOCEND"))
ens <- ens[!is.na(ens$CHRLOC) & !is.na(ens$CHRLOCCHR), ]
ens$chr <- gsub("^chr", "", ens$CHRLOCCHR)
ens <- ens[ens$chr %in% as.character(1:22), ]
ens$pos <- abs(ens$CHRLOC)
ens <- ens[order(as.integer(ens$chr), ens$pos), ]
ens <- ens[!duplicated(ens$SYMBOL), ]
ens <- ens[ens$SYMBOL %in% rownames(expr), ]
say("autosomal genes with position：", nrow(ens))
expr_ord <- expr[ens$SYMBOL, , drop = FALSE]

# 参考 = marker 注释的非恶性细胞
ref_idx <- obj$cell_type != "Malignant"
if (sum(ref_idx) < 50) stop("non-malignant reference too few")
ref_mean <- rowMeans(expr_ord[, ref_idx, drop = FALSE])
resid <- expr_ord - ref_mean
# 染色体上 101 基因滑动平均（基因 × 细胞矩阵；按染色体顺序）
smooth_by_chr <- function(mat, chr) {
  out <- matrix(NA_real_, nrow(mat), ncol(mat))
  rownames(out) <- rownames(mat); colnames(out) <- colnames(mat)
  for (ch in unique(chr)) {
    idx <- which(chr == ch)
    if (length(idx) < 5) next
    x <- mat[idx, , drop = FALSE]
    w <- min(101, length(idx)); k <- floor(w / 2)
    lo <- pmax(1, seq_len(nrow(x)) - k)
    hi <- pmin(nrow(x), seq_len(nrow(x)) + k)
    for (j in seq_len(ncol(x))) {
      cs <- c(0, cumsum(x[, j]))
      out[idx, j] <- (cs[hi + 1] - cs[lo]) / (hi - lo + 1)
    }
  }
  out
}
sm <- smooth_by_chr(resid, ens$chr)
cnv_burden <- colMeans(sm^2, na.rm = TRUE)
sd_baseline <- mean(cnv_burden[ref_idx])
z_cnv <- (cnv_burden - mean(cnv_burden[ref_idx])) / sd(cnv_burden[ref_idx])
# 以非恶性参考分布定义 aneuploid-like（> mean + 2 SD）；仅作为相对阈值，需谨慎
aneuploid_like <- cnv_burden > (mean(cnv_burden[ref_idx]) + 2 * sd(cnv_burden[ref_idx]))
tab <- data.frame(cell = colnames(expr), cell_type = obj$cell_type,
                  marker_malignant = obj$cell_type == "Malignant",
                  cnv_burden = as.numeric(cnv_burden),
                  cnv_z = as.numeric(z_cnv), aneuploid_like = aneuploid_like)
write.csv(tab, "results/tables/scRNA_cnv_scores.csv", row.names = FALSE)

auc <- as.numeric(wilcox.test(cnv_burden[tab$marker_malignant], cnv_burden[!tab$marker_malignant])$statistic) /
  (sum(tab$marker_malignant) * sum(!tab$marker_malignant))
say("marker Malignant vs non-malignant CNV burden AUC = ", round(auc, 3))
by <- do.call(rbind, lapply(split(tab, tab$cell_type), function(d) data.frame(
  cell_type = d$cell_type[1], n = nrow(d), mean_cnv = mean(d$cnv_burden),
  median_cnv = median(d$cnv_burden), prop_aneuploid_like = mean(d$aneuploid_like)
)))
by <- by[order(-by$mean_cnv), ]
write.csv(by, "results/tables/scRNA_cnv_by_celltype.csv", row.names = FALSE)
print(by, digits = 3)

# 核心基因来源：marker Malignant vs CNV-defined aneuploid-like
core <- c("KIF20A","TIMP1","CAPG","HOTAIR","STEAP3","GALNT14","GLS2")
core <- intersect(core, rownames(expr))
res_core <- do.call(rbind, lapply(core, function(g) {
  data.frame(gene = g,
             pct_marker_malignant = mean(expr[g, tab$marker_malignant] > 0),
             pct_nonmalignant = mean(expr[g, !tab$marker_malignant] > 0),
             pct_aneuploid_like = mean(expr[g, tab$aneuploid_like] > 0),
             pct_non_aneuploid_like = mean(expr[g, !tab$aneuploid_like] > 0),
             mean_marker_malignant = mean(expr[g, tab$marker_malignant]),
             mean_nonmalignant = mean(expr[g, !tab$marker_malignant]))
}))
write.csv(res_core, "results/tables/scRNA_cnv_core_validation.csv", row.names = FALSE)
print(res_core, digits = 3)

p <- ggplot(tab, aes(x = cell_type, y = cnv_burden, fill = cell_type)) +
  geom_violin(scale = "width", trim = TRUE, colour = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", colour = "black") +
  coord_flip() + guides(fill = "none") +
  labs(x = NULL, y = "CNV burden (mean squared smoothed residual)",
       title = "CNV burden by marker-defined cell type (GSE84465)") +
  theme_bw(base_size = 11)
ggsave("results/figures/scRNA_CNV_burden.png", p, width = 7, height = 4.8, dpi = 300)
say("written results/tables/scRNA_cnv_*.csv and results/figures/scRNA_CNV_burden.png")
