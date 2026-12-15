# ============================================================
# 15b_scRNA_malignant.R
# 用途：在恶性细胞内部再看一次——核心基因是否仍与铁死亡评分同步
# 背景：GSE84465 里 TIMP1/CAPG 主要来自髓系细胞，HOTAIR/STEAP3 来自恶性细胞；
#       这一步避免把"免疫细胞的铁死亡"误当成"肿瘤细胞的铁死亡"
# ============================================================

if (!dir.exists(".home")) dir.create(".home")
Sys.setenv(HOME = normalizePath(".home"))
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

obj <- readRDS("data/processed/GSE84465_seurat.rds")
core <- c("KIF20A","TIMP1","CAPG","HOTAIR","STEAP3","GALNT14","GLS2")
core <- intersect(core, rownames(obj))

dat <- GetAssayData(obj, layer = "data")
# 每个细胞的核心基因得分：基因内 z-score 后取均值（避免单个高表达基因主导）
z <- t(scale(t(as.matrix(dat[core, , drop = FALSE]))))
z[is.na(z)] <- 0
obj$core_score <- colMeans(z)

mal <- subset(obj, subset = cell_type == "Malignant")
say("恶性细胞数：", ncol(mal))
say("恶性细胞中核心基因得分与铁死亡评分的 Spearman rho = ",
    round(cor(mal$core_score, mal$Ferroptosis1, method = "spearman"), 3))

mlt <- data.frame(core_score = mal$core_score, ferroptosis = mal$Ferroptosis1)
mlt$group <- ifelse(mlt$core_score > median(mlt$core_score), "Core-high", "Core-low")
mlt$group <- factor(mlt$group, levels = c("Core-low", "Core-high"))
print(tapply(mlt$ferroptosis, mlt$group, mean))
say("Core-high vs Core-low 的 Wilcoxon P = ",
    signif(wilcox.test(ferroptosis ~ group, mlt)$p.value, 3))

p1 <- ggplot(mlt, aes(x = group, y = ferroptosis, fill = group)) +
  geom_violin(scale = "width", trim = TRUE) + geom_boxplot(width = 0.15, fill = "white") +
  scale_fill_manual(values = c(`Core-low` = "#2E86C1", `Core-high` = "#C0392B"), guide = "none") +
  labs(x = NULL, y = "Ferroptosis score", title = "Malignant cells only (GSE84465)") +
  theme_bw(base_size = 11)
ggsave("results/figures/scRNA_malignant_core_vs_ferroptosis.png", p1, width = 5.4, height = 4.6, dpi = 300)

p2 <- FeaturePlot(obj, features = "Ferroptosis1", pt.size = 0.5) +
  labs(title = "Ferroptosis score (all cells)")
ggsave("results/figures/scRNA_ferroptosis_umap.png", p2, width = 6.4, height = 5.4, dpi = 300)

p3 <- FeaturePlot(obj, features = "core_score", pt.size = 0.5) +
  labs(title = "Core-gene score (all cells)")
ggsave("results/figures/scRNA_core_score_umap.png", p3, width = 6.4, height = 5.4, dpi = 300)

# 每个基因在哪类细胞里"贡献最多"：细胞类型 × 基因 平均表达，按行标准化后取最大值
avg <- as.matrix(AverageExpression(obj, features = core, group.by = "cell_type", assays = "RNA")$RNA)
frac <- round(100 * sweep(avg, 1, rowSums(avg), "/"), 1)
write.csv(data.frame(gene = rownames(frac), as.data.frame(frac), check.names = FALSE),
          "results/tables/scRNA_core_share_by_celltype.csv", row.names = FALSE)
say("各核心基因主要来源细胞（占比 %）：")
print(frac)

say("")
say("---- 验收 ----")
say("1) 恶性细胞内部 rho > 0 且 Core-high 组铁死亡评分更高 → 评分在肿瘤细胞里也成立；")
say("2) 若 rho 接近 0，说明这个评分主要反映免疫细胞成分，论文里必须改口径。")
