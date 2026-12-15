# ============================================================
# 21_scRNA_neftel.R
# 独立单细胞验证：GSE131928（Neftel et al. 2019）7930 细胞、28 例成人/儿童
# IDH 野生型胶质母细胞瘤，来源 Broad Single Cell Portal SCP393（作者细胞注释：
# Malignant / Macrophage / Oligodendrocyte / T-cell）。
# 目的：检验 7 个核心基因的细胞来源是否在独立队列里复现；在恶性细胞内部
# 检验核心基因得分是否仍与铁死亡评分同步。
# 输入：data/processed/neftel_expr_selected.csv.gz（21a_fetch_neftel_scp.py 生成）
#       data/processed/neftel_cells.csv
# 输出：results/tables/neftel_*.csv；results/figures/Neftel_*.png；data/processed/neftel_cells_scores.rds
# ============================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

core <- c("KIF20A","TIMP1","CAPG","HOTAIR","STEAP3","GALNT14","GLS2")
cells <- fread("data/processed/neftel_cells.csv")
expr <- fread("data/processed/neftel_expr_selected.csv.gz")
genes <- expr$gene
mat <- as.matrix(expr[, -1, with = FALSE])
rownames(mat) <- genes
stopifnot(identical(colnames(mat), cells$cell))
say("细胞数：", ncol(mat), "；基因数：", nrow(mat), "；核心基因：", sum(core %in% genes), "/7")

celltypes <- c("Malignant","Macrophage","Oligodendrocyte","T-cell")
cells$CellAssignment <- factor(cells$CellAssignment, levels = celltypes)

# ---------- 1. 核心基因的细胞类型分布 ----------
ct <- as.character(cells$CellAssignment)
tab <- list(); share <- list()
for (g in core) {
  v <- mat[g, ]
  avg <- tapply(v, ct, mean)
  pct <- tapply(v > 0, ct, mean) * 100
  med <- tapply(v, ct, median)
  tab[[g]] <- data.frame(gene = g, celltype = names(avg), n = as.integer(table(ct)[names(avg)]),
                         pct_expr = round(as.numeric(pct), 1), mean_expr = round(as.numeric(avg), 3),
                         median_expr = round(as.numeric(med), 3))
  tot <- tapply(v, ct, sum)
  share[[g]] <- data.frame(gene = g, celltype = names(tot),
                           share_pct = round(100 * as.numeric(tot) / sum(tot), 1))
}
tab <- do.call(rbind, tab); rownames(tab) <- NULL
share <- do.call(rbind, share); rownames(share) <- NULL
# 细胞类型相对丰度 = 该群平均表达 / 该基因跨全部细胞平均表达（避免总细胞数偏倚）
tab$mean_all <- round(rep(rowMeans(mat[core, , drop = FALSE]), each = length(celltypes)), 3)
tab$rel_mean <- round(tab$mean_expr / tab$mean_all, 2)
tab$top_by_mean <- sapply(tab$gene, function(g) {
  sub <- tab[tab$gene == g, ]
  sub$celltype[which.max(sub$mean_expr)]
})
write.csv(tab, "results/tables/neftel_core_by_celltype.csv", row.names = FALSE)
write.csv(share, "results/tables/neftel_core_share_by_celltype.csv", row.names = FALSE)
say("按每细胞平均表达判定的最高细胞类型：")
print(unique(tab[, c("gene", "top_by_mean")]))
say("各核心基因主要来源细胞（占该基因总表达的 %）：")
print(reshape(share[, c("gene","celltype","share_pct")], idvar = "gene", timevar = "celltype", direction = "wide"))

# ---------- 2. 铁死亡评分（FerrDb 基因内 z-score 后均值，剔除 7 个核心基因避免循环）----------
zs <- t(scale(t(mat)))
zs[is.na(zs)] <- 0
ferr_genes <- setdiff(genes, core)
ferro <- colMeans(zs[ferr_genes, , drop = FALSE])       # 主分析：515 个 FerrDb 基因
ferro_all <- colMeans(zs[genes, , drop = FALSE])         # 敏感性：含核心基因 522 个
core_score <- colMeans(zs[core, , drop = FALSE])
cells$ferroptosis_score <- ferro
cells$ferroptosis_score_incl_core <- ferro_all
cells$core_score <- core_score
saveRDS(cells, "data/processed/neftel_cells_scores.rds")

ft <- aggregate(ferro ~ CellAssignment, data = cells, FUN = function(x) c(n = length(x), mean = mean(x), median = median(x), sd = sd(x)))
ft <- data.frame(celltype = ft$CellAssignment,
                 n = ft$ferro[, "n"], mean = round(ft$ferro[, "mean"], 4),
                 median = round(ft$ferro[, "median"], 4), sd = round(ft$ferro[, "sd"], 4))
ft$wilcox_vs_malignant_P <- sapply(ft$celltype, function(k) {
  if (k == "Malignant") return(NA)
  wilcox.test(cells$ferroptosis_score[cells$CellAssignment == k],
              cells$ferroptosis_score[cells$CellAssignment == "Malignant"])$p.value
})
write.csv(ft, "results/tables/neftel_ferroptosis_by_celltype.csv", row.names = FALSE)
print(ft)

# ---------- 3. 恶性细胞内部：核心基因得分 vs 铁死亡评分 ----------
mal <- cells[cells$CellAssignment == "Malignant", ]
ct_res <- suppressWarnings(cor.test(mal$core_score, mal$ferroptosis_score, method = "spearman"))
ct_all <- suppressWarnings(cor.test(mal$core_score, mal$ferroptosis_score_incl_core, method = "spearman"))
mal$core_group <- ifelse(mal$core_score > median(mal$core_score), "Core-high", "Core-low")
mal$core_group <- factor(mal$core_group, levels = c("Core-low", "Core-high"))
wt <- wilcox.test(ferroptosis_score ~ core_group, data = mal)
wt_all <- wilcox.test(ferroptosis_score_incl_core ~ core_group, data = mal)
res <- data.frame(n_malignant = nrow(mal),
                  spearman_rho = round(as.numeric(ct_res$estimate), 3),
                  spearman_P = signif(ct_res$p.value, 3),
                  rho_incl_core = round(as.numeric(ct_all$estimate), 3),
                  P_incl_core = signif(ct_all$p.value, 3),
                  core_high_mean = round(mean(mal$ferroptosis_score[mal$core_group == "Core-high"]), 4),
                  core_low_mean = round(mean(mal$ferroptosis_score[mal$core_group == "Core-low"]), 4),
                  wilcox_P = signif(wt$p.value, 3),
                  wilcox_P_incl_core = signif(wt_all$p.value, 3))
write.csv(res, "results/tables/neftel_malignant_correlation.csv", row.names = FALSE)
print(res)

# ---------- 4. 图 ----------
base_theme <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())

p1 <- ggplot(cells, aes(tSNE_1, tSNE_2, colour = CellAssignment)) +
  geom_point(size = 0.18, alpha = 0.75) +
  scale_colour_manual(values = c(Malignant = "#386CB0", Macrophage = "#E41A1C",
                                 Oligodendrocyte = "#4DAF4A", `T-cell` = "#984EA3")) +
  labs(x = "tSNE 1", y = "tSNE 2", colour = "Cell class",
       title = "GSE131928 (Neftel, 7,930 cells): author cell classes") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) + base_theme
ggsave("results/figures/Neftel_celltype_tsne.png", p1, width = 6.4, height = 5.2, dpi = 300)

pd <- merge(tab, data.frame(celltype = celltypes, n_cells = as.integer(table(ct)[celltypes])), by = "celltype")
pd$celltype <- factor(pd$celltype, levels = rev(celltypes))
pd$gene <- factor(pd$gene, levels = core)
p2 <- ggplot(pd, aes(gene, celltype)) +
  geom_point(aes(size = pct_expr, colour = mean_expr)) +
  scale_size_area(max_size = 8, name = "Percent\nexpressed") +
  scale_colour_gradient(low = "grey88", high = "#3B0F70", name = "Mean\nexpression") +
  labs(x = NULL, y = NULL, title = "Core genes across cell classes (GSE131928)") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave("results/figures/Neftel_dotplot_core.png", p2, width = 6.6, height = 4.2, dpi = 300)

p3 <- ggplot(cells, aes(CellAssignment, ferroptosis_score, fill = CellAssignment)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.3) +
  geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.4, linewidth = 0.3) +
  scale_fill_manual(values = c(Malignant = "#386CB0", Macrophage = "#E41A1C",
                               Oligodendrocyte = "#4DAF4A", `T-cell` = "#984EA3"), guide = "none") +
  labs(x = NULL, y = "Ferroptosis score (mean z, 515 FerrDb genes)",
       title = "Ferroptosis activity by cell class (GSE131928)") + base_theme
ggsave("results/figures/Neftel_ferroptosis_by_celltype.png", p3, width = 5.6, height = 4.4, dpi = 300)

p4 <- ggplot(mal, aes(core_group, ferroptosis_score, fill = core_group)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.3) +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.4, linewidth = 0.3) +
  scale_fill_manual(values = c(`Core-low` = "#2E86C1", `Core-high` = "#C0392B"), guide = "none") +
  labs(x = NULL, y = "Ferroptosis score",
       title = sprintf("Malignant cells (GSE131928): rho = %.3f, P = %.2g", ct_res$estimate, ct_res$p.value)) +
  base_theme
ggsave("results/figures/Neftel_malignant_core_vs_ferroptosis.png", p4, width = 6.0, height = 4.6, dpi = 300)

# 核心基因表达占比堆叠条形图
sh <- share; sh$celltype <- factor(sh$celltype, levels = rev(celltypes)); sh$gene <- factor(sh$gene, levels = core)
p5 <- ggplot(sh, aes(gene, share_pct, fill = celltype)) + geom_col(width = 0.72) +
  scale_fill_manual(values = c(Malignant = "#386CB0", Macrophage = "#E41A1C",
                               Oligodendrocyte = "#4DAF4A", `T-cell` = "#984EA3")) +
  labs(x = NULL, y = "Share of total expression (%)", fill = "Cell class",
       title = "Cell-class origin of core genes (GSE131928)") + base_theme +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave("results/figures/Neftel_core_share.png", p5, width = 6.4, height = 4.2, dpi = 300)

say("")
say("---- 验收 ----")
say("1) 核心基因的细胞来源：HOTAIR/STEAP3 是否仍以恶性细胞为主，TIMP1/CAPG 是否仍以髓系（Macrophage）为主；")
say("2) 恶性细胞内部 core-high 组铁死亡评分是否显著高于 core-low；")
say("3) 与 GSE84465（rho = 0.486）方向和量级是否一致。")
