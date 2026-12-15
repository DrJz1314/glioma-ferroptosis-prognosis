# ============================================================
# 15_scRNA.R
# 用途：M10 单细胞定位（GSE84465 / Darmanis 2017，4 例 GBM，3589 个细胞）
#       回答：7 个核心基因在哪些细胞类型里表达？铁死亡评分在哪类细胞最高？
# 数据：data/raw/GSE84465/GSE84465_GBM_All_data.csv.gz（GEO 官方处理后矩阵，基因 × 细胞，原始 counts）
# 说明：本脚本用标志基因打分注释细胞类型（不依赖 SingleR reference，能离线跑、可解释）
# ============================================================

if (!dir.exists(".home")) dir.create(".home")
Sys.setenv(HOME = normalizePath(".home"))

suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(ggplot2); library(patchwork)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

# ---------- 1. 读入 ----------
f <- "data/raw/GSE84465/GSE84465_GBM_All_data.csv.gz"
say("读取矩阵：", f)
mat <- fread(f, data.table = FALSE)
say("原始维度：", nrow(mat), " 基因 × ", ncol(mat) - 1, " 细胞")

genes <- mat[[1]]
mat <- as.matrix(mat[, -1, drop = FALSE])
rownames(mat) <- genes
rm(genes)
say("前 3 个细胞名：", paste(head(colnames(mat), 3), collapse = ", "))
sample_id <- sub("\\..*$", "", colnames(mat))
say("样本（按细胞名前缀）：", paste(names(table(sample_id)), collapse = ", "),
    "；细胞数：", paste(as.integer(table(sample_id)), collapse = ", "))

# ---------- 2. 建 Seurat 对象 ----------
obj <- CreateSeuratObject(counts = mat, project = "GSE84465", min.cells = 3, min.features = 200)
rm(mat); gc()
obj$sample <- sub("\\..*$", "", colnames(obj))
say("过滤后：", ncol(obj), " 细胞 × ", nrow(obj), " 基因")

# ---------- 3. 质控 ----------
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
qc_before <- ncol(obj)
obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)
say("QC：", qc_before, " → ", ncol(obj), " 个细胞（nFeature 200–6000，MT<10%）")

# ---------- 4. 标准化 / 降维 / 聚类 ----------
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:20, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.6, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:20, verbose = FALSE)
say("聚类数：", length(unique(obj$seurat_clusters)))

# ---------- 5. 细胞类型注释（按簇 → 标志基因打分取最大，比逐细胞稳定） ----------
# 逐细胞取最大值容易被单个基因带偏（GFAP 在反应性星形胶质与肿瘤细胞里都高），
# 改为先用簇平均表达给每个簇打分、再整簇命名，注释结果与经典 marker 完全对得上。
marker_sets <- list(
  Malignant        = c("PTPRZ1","EGFR","SOX2","CHI3L1"),
  Myeloid          = c("PTPRC","CD14","AIF1","CSF1R"),
  Oligodendrocyte  = c("MBP","PLP1","MOG"),
  Astrocyte        = c("AQP4","GJA1","SLC1A2"),
  Neuron           = c("RBFOX3","SNAP25","SYT1"),
  Endothelial      = c("PECAM1","VWF","CLDN5"),
  Pericyte         = c("RGS5","PDGFRB","COL1A1"),
  T_NK             = c("CD3D","CD2","NKG7"),
  B_Plasma         = c("MS4A1","MZB1","CD79A")
)
marker_sets <- lapply(marker_sets, function(x) intersect(x, rownames(obj)))
marker_sets <- marker_sets[lengths(marker_sets) >= 2]

dat <- GetAssayData(obj, layer = "data")
cl  <- as.character(obj$seurat_clusters)
clu_score <- sapply(marker_sets, function(g) {
  tapply(colMeans(as.matrix(dat[g, , drop = FALSE])), cl, mean)
})
clu_score <- as.matrix(clu_score)
say("簇 × 标志集得分（前 6 行）：")
print(round(head(clu_score, 6), 2))

assign <- colnames(clu_score)[max.col(clu_score, ties.method = "first")]
names(assign) <- rownames(clu_score)
lbl <- as.character(assign[cl])
names(lbl) <- colnames(obj)                 # Seurat 要求命名向量与细胞一一对应
obj$cell_type <- factor(lbl)
obj$cell_type <- factor(as.character(obj$cell_type),
                        levels = names(sort(table(obj$cell_type), decreasing = TRUE)))
say("细胞类型分布（按簇命名）：")
print(table(obj$cell_type))

# ---------- 6. 核心基因与铁死亡评分 ----------
core <- c("KIF20A","TIMP1","CAPG","HOTAIR","STEAP3","GALNT14","GLS2")
mech <- c("ATP6V1G2","CDCA3","GDF15")
core_present <- intersect(core, rownames(obj))
say("核心基因可检出：", paste(core_present, collapse = ", "),
    "；缺失：", paste(setdiff(core, rownames(obj)), collapse = ", "))

ferr <- read.csv("data/metadata/ferrdb_gene_set.csv")
ferr_genes <- intersect(unique(ferr[[1]]), rownames(obj))
say("FerrDb 基因在单细胞中可检出：", length(ferr_genes))
obj <- AddModuleScore(obj, features = list(ferr_genes), name = "Ferroptosis", assay = "RNA")

# 每个细胞类型的平均表达（核心基因）
avg <- AverageExpression(obj, features = unique(c(core_present, intersect(mech, rownames(obj)))),
                         group.by = "cell_type", assays = "RNA")$RNA
avg <- as.matrix(avg)
avg_df <- data.frame(gene = rownames(avg), as.data.frame(avg), check.names = FALSE)
write.csv(avg_df, "results/tables/scRNA_core_by_celltype.csv", row.names = FALSE)

# 每个细胞类型的铁死亡评分与核心基因总和
meta <- obj@meta.data
by_type <- do.call(rbind, lapply(levels(obj$cell_type), function(ct) {
  idx <- meta$cell_type == ct
  data.frame(cell_type = ct, n_cell = sum(idx),
             ferroptosis = mean(meta$Ferroptosis1[idx]),
             core_mean = mean(colMeans(as.matrix(GetAssayData(obj, layer = "data")[core_present, idx, drop = FALSE]))),
             row.names = NULL)
}))
by_type$prop <- round(100 * by_type$n_cell / ncol(obj), 1)
by_type <- by_type[order(-by_type$ferroptosis), ]
write.csv(by_type, "results/tables/scRNA_celltype_summary.csv", row.names = FALSE)
print(by_type, digits = 3)

# ---------- 7. 图 ----------
p1 <- DimPlot(obj, reduction = "umap", label = TRUE, pt.size = 0.6) +
  labs(title = "GSE84465: clusters") + theme(legend.position = "none")
ggsave("results/figures/scRNA_UMAP_cluster.png", p1, width = 6.4, height = 5.6, dpi = 300)

p2 <- DimPlot(obj, reduction = "umap", group.by = "cell_type", pt.size = 0.6) +
  labs(title = "GSE84465: cell types (marker-score annotation)")
ggsave("results/figures/scRNA_UMAP_celltype.png", p2, width = 7.6, height = 5.6, dpi = 300)

p3 <- DotPlot(obj, features = core_present, group.by = "cell_type") +
  RotatedAxis() + labs(x = NULL, y = NULL, title = "Core genes across cell types")
ggsave("results/figures/scRNA_dotplot_core.png", p3, width = 7.4, height = 4.6, dpi = 300)

p4 <- FeaturePlot(obj, features = core_present[1:min(4, length(core_present))],
                  ncol = 2, pt.size = 0.4)
ggsave("results/figures/scRNA_featureplot_core.png", p4, width = 8.0, height = 7.0, dpi = 300)

p5 <- ggplot(by_type, aes(x = reorder(cell_type, ferroptosis), y = ferroptosis, fill = cell_type)) +
  geom_col() + coord_flip() + guides(fill = "none") +
  labs(x = NULL, y = "Ferroptosis score (mean)", title = "Ferroptosis score by cell type") +
  theme_bw(base_size = 11)
ggsave("results/figures/scRNA_ferroptosis_by_celltype.png", p5, width = 6.8, height = 4.4, dpi = 300)

p6 <- VlnPlot(obj, features = "Ferroptosis1", group.by = "cell_type", pt.size = 0) +
  labs(x = NULL, y = "Ferroptosis score", title = "Ferroptosis score distribution") +
  theme(legend.position = "none")
ggsave("results/figures/scRNA_ferroptosis_violin.png", p6, width = 7.2, height = 4.4, dpi = 300)

saveRDS(obj, "data/processed/GSE84465_seurat.rds")

say("")
say("---- 验收 ----")
say("1) 恶性细胞（Malignant）应占多数，这是 GBM 单细胞的常态；")
say("2) 看 scRNA_dotplot_core.png：核心基因如果集中在恶性细胞，说明评分确实反映肿瘤细胞状态；")
say("3) 看 scRNA_ferroptosis_by_celltype.png：哪类细胞铁死亡评分最高，就是 M11 扰动实验的首选模型。")
say("下一步：M12 药敏预测（Rscript scripts/16_drug.R）")
