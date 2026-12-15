# ============================================================
# 08_wgcna.R
# 用途：在 GSE4290 的 153 例肿瘤样本里做共表达网络，找出与 WHO 分级 / 铁死亡活性
#       显著相关的模块，并从中挑 hub 基因（方案 M3）
# 前置：data/processed/GSE4290_expr.rds、data/processed/GSE4290_pheno.csv
#       data/metadata/ferrdb_gene_set.csv
# 产物：results/tables/WGCNA_module_assignment.csv、WGCNA_hub_genes.csv、WGCNA_module_trait.csv
#       results/figures/WGCNA_softthreshold.png、WGCNA_dendrogram.png、WGCNA_module_trait.png
#       results/wgcna/GSE4290_wgcna.rds（完整对象，后面复核用）
# ============================================================

suppressPackageStartupMessages({
  library(WGCNA); library(GSVA); library(ggplot2); library(Biobase)
})
options(stringsAsFactors = FALSE)
allowWGCNAThreads(nThreads = 4)
dir.create("results/wgcna", showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(paste0(...), "\n")

# ---------- 1. 输入：只留肿瘤样本 ----------
e  <- readRDS("data/processed/GSE4290_expr.rds")
if (is(e, "ExpressionSet")) e <- exprs(e)
ph <- read.csv("data/processed/GSE4290_pheno.csv", stringsAsFactors = FALSE)
idx <- match(colnames(e), ph$sample)
ph  <- ph[idx, ]
keep <- ph$group == "Glioma"
e   <- e[, keep]; ph <- ph[keep, ]
say("肿瘤样本：", ncol(e), "；基因：", nrow(e))

# ---------- 2. 性状：分级 + GBM 指示 + 铁死亡 ssGSEA 评分 ----------
ferr <- read.csv("data/metadata/ferrdb_gene_set.csv", stringsAsFactors = FALSE)
fgene_col <- grep("symbol|gene", colnames(ferr), ignore.case = TRUE, value = TRUE)[1]
fgenes <- intersect(unique(ferr[[fgene_col]]), rownames(e))
say("FerrDb 基因在矩阵中命中：", length(fgenes), " / ", length(unique(ferr[[fgene_col]])))

ss <- gsva(ssgseaParam(e, list(ferroptosis = fgenes)), verbose = FALSE)
ferr_score <- as.numeric(ss[1, ])

traits <- data.frame(
  grade_num  = as.numeric(factor(ph$grade, levels = c("II", "III", "IV"))),
  is_GBM     = as.integer(ph$grade == "IV"),
  ferroptosis = ferr_score,
  row.names  = colnames(e)
)
say("性状表："); print(summary(traits))

# ---------- 3. 选基因（MAD top 5000）+ 样本检查 ----------
mads <- apply(e, 1, mad, na.rm = TRUE)
sel  <- order(mads, decreasing = TRUE)[1:min(5000, length(mads))]
datExpr <- t(e[sel, ])
gsg <- goodSamplesGenes(datExpr, verbose = 0)
say("goodSamplesGenes：", gsg$allOK, "；剔除基因 ", sum(!gsg$goodGenes), "、样本 ", sum(!gsg$goodSamples))
if (!gsg$allOK) {
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
  traits  <- traits[rownames(datExpr), ]
}

# ---------- 4. 软阈值 ----------
powers <- c(1:10, seq(12, 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed", verbose = 0)
tab <- data.frame(power = sft$powerEstimate, R2 = sft$fitIndices[, 2],
                  slope = -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 3])
png("results/figures/WGCNA_softthreshold.png", width = 1400, height = 600, res = 150)
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft threshold (power)", ylab = "Scale free topology model fit, signed R^2",
     type = "n", main = "Scale independence")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, col = "red")
abline(h = 0.85, col = "blue", lty = 2)
plot(sft$fitIndices[, 1], sft$fitIndices[, 5], type = "n",
     xlab = "Soft threshold (power)", ylab = "Mean connectivity", main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, col = "red")
dev.off()

beta <- sft$powerEstimate
if (is.na(beta)) {
  # 自动选择失败时退化为“R2 >= 0.85 的最小 power”，再不行取 6
  cand <- sft$fitIndices[-sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2] >= 0.85, 1]
  beta <- if (length(cand)) min(cand) else 6
  say("pickSoftThreshold 未给出建议值，改用 R2>=0.85 的最小 power：", beta)
}
say("选定软阈值 beta = ", beta)

# ---------- 5. 建网 + 模块 ----------
net <- blockwiseModules(datExpr, power = beta, networkType = "signed",
                        TOMType = "signed", minModuleSize = 30, deepSplit = 2,
                        mergeCutHeight = 0.25, numericLabels = TRUE,
                        pamRespectsDendro = FALSE, maxBlockSize = 6000,
                        verbose = 0)
say("模块数（含 grey）：", length(unique(net$colors)))
print(table(net$colors))

png("results/figures/WGCNA_dendrogram.png", width = 1600, height = 900, res = 150)
plotDendroAndColors(net$dendrograms[[1]], labels2colors(net$colors[net$blockGenes[[1]]]),
                    "Module colors", dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05, main = "GSE4290 gene dendrogram")
dev.off()

mods <- data.frame(gene = colnames(datExpr),
                   module = labels2colors(net$colors),
                   stringsAsFactors = FALSE)
write.csv(mods, "results/tables/WGCNA_module_assignment.csv", row.names = FALSE)
say("各模块基因数："); print(table(mods$module))

# ---------- 6. 模块–性状相关 ----------
MEs <- moduleEigengenes(datExpr, colors = labels2colors(net$colors))$eigengenes
MEs <- orderMEs(MEs)
mt  <- cor(MEs, traits, use = "p")
mtp <- corPvalueStudent(mt, nrow(datExpr))

write.csv(data.frame(module = rownames(mt), mt, check.names = FALSE),
          "results/tables/WGCNA_module_trait.csv", row.names = FALSE)

# 用 ggplot 画模块-性状热图（比 labeledHeatmap 稳，且便于后续改配色）
mt_long <- as.data.frame(as.table(mt))
p_long  <- as.data.frame(as.table(mtp))
mt_long$p <- p_long$Freq
mt_long$label <- paste0(signif(mt_long$Freq, 2), "\n(", signif(mt_long$p, 2), ")")
mt_long$Var1 <- factor(mt_long$Var1, levels = rownames(mt))
mt_long$Var2 <- factor(mt_long$Var2, levels = colnames(mt))
p_heat <- ggplot(mt_long, aes(Var2, Var1, fill = Freq)) +
  geom_tile(color = "white") +
  geom_text(aes(label = label), size = 3) +
  scale_fill_gradient2(low = "#2E86C1", mid = "white", high = "#C0392B",
                       midpoint = 0, limits = c(-1, 1), name = "correlation") +
  labs(x = NULL, y = NULL, title = "Module-trait relationships (GSE4290)") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave("results/figures/WGCNA_module_trait.png", p_heat, width = 6.5, height = 4.2, dpi = 300)


# ---------- 7. hub 基因：目标模块中 |kME|>=0.8 且 |GS|>=0.5 ----------
# 目标模块 = 与 grade_num 或 ferroptosis 相关 |r|>=0.3 且 P<0.05 的模块（排除 grey）
target <- rownames(mt)[apply(mtp[, c("grade_num", "ferroptosis"), drop = FALSE], 1,
                             function(p) any(p < 0.05)) &
                       apply(abs(mt[, c("grade_num", "ferroptosis"), drop = FALSE]), 1,
                             function(r) any(r >= 0.3))]
target <- setdiff(target, "MEgrey")
target_colors <- sub("^ME", "", target)
say("与分级或铁死亡显著相关的模块：", paste(target, collapse = ", "))

# 保存完整对象（含模块、性状、软阈值），后面任何一步出错都不用重跑建网
saveRDS(list(net = net, MEs = MEs, traits = traits, datExpr = datExpr, beta = beta,
             targets = target, mt = mt, mtp = mtp),
        "results/wgcna/GSE4290_wgcna.rds")

hub_all <- list()
for (mc in target_colors) {
  genes <- mods$gene[mods$module == mc]
  if (length(genes) < 10) next
  kme <- cor(datExpr[, genes], MEs[[paste0("ME", mc)]], use = "p")
  # GS：基因与性状的相关系数
  gs_grade <- cor(datExpr[, genes], traits$grade_num, use = "p")
  gs_ferr  <- cor(datExpr[, genes], traits$ferroptosis, use = "p")
  df <- data.frame(gene = genes, module = mc, kME = as.numeric(kme),
                   GS_grade = as.numeric(gs_grade), GS_ferroptosis = as.numeric(gs_ferr))
  df$hub <- (abs(df$kME) >= 0.8) &
            (abs(df$GS_grade) >= 0.5 | abs(df$GS_ferroptosis) >= 0.5)
  hub_all[[mc]] <- df
}
hub <- do.call(rbind, hub_all)
if (is.null(hub)) { say("没有模块达到阈值，请检查阈值或数据"); quit(save = "no") }
write.csv(hub, "results/tables/WGCNA_module_genes.csv", row.names = FALSE)
hub_sig <- hub[hub$hub, ]
tier <- "严格：|kME|>=0.8 且 |GS|>=0.5"
if (nrow(hub_sig) == 0) {
  # 回退一档：kME 是模块内连接度，是 hub 的核心定义；GS 门槛放宽到 0.3
  hub_sig <- hub[abs(hub$kME) >= 0.8 & (abs(hub$GS_grade) >= 0.3 | abs(hub$GS_ferroptosis) >= 0.3), ]
  tier <- "回退一：|kME|>=0.8 且 |GS|>=0.3"
}
if (nrow(hub_sig) == 0) {
  # 再回退：每个目标模块取 |kME| 与 |GS| 乘积的前 5%
  score <- abs(hub$kME) * pmax(abs(hub$GS_grade), abs(hub$GS_ferroptosis))
  cut <- quantile(score, 0.95, na.rm = TRUE)
  hub_sig <- hub[score >= cut, ]
  tier <- "回退二：模块内综合得分（|kME|x|GS|）前 5%"
}
hub_sig <- hub_sig[order(-abs(hub_sig$kME)), ]
write.csv(hub_sig, "results/tables/WGCNA_hub_genes.csv", row.names = FALSE)
say("hub 判定档位：", tier)
say("hub 基因数：", nrow(hub_sig))
say("hit hub 示例：", paste(head(hub_sig$gene, 20), collapse = ", "))


say("")
say("---- 验收 ----")
say("1) 软阈值图的 R2 曲线应在 beta=4~8 附近越过 0.85；")
say("2) 模块数 5~20 个较常见；模块-性状热图里应至少有一个模块与 grade_num 显著相关；")
say("3) hub 基因 20~200 个都正常，后面要交给三交集继续缩小。")
say("下一步：Rscript scripts/09_three_intersect.R")
