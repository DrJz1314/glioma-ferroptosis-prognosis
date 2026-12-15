suppressPackageStartupMessages({
  library(Seurat); library(CellChat); library(ggplot2); library(data.table); library(patchwork)
})
.libPaths(c("Rlibs", .libPaths()))
options(stringsAsFactors = FALSE)
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
FIGDIR <- "results/figures"

o <- readRDS("data/processed/GSE84465_seurat.rds")
meta <- o@meta.data
meta$ferro_group <- ifelse(meta$Ferroptosis1 > median(meta$Ferroptosis1), "HighFerr", "LowFerr")
# 为消除组成差异：按细胞类型分层，取两组每类最小细胞数等量抽样；Neuron 太少，剔除
keep_types <- c("Myeloid", "Malignant", "Oligodendrocyte", "Astrocyte", "Pericyte")
meta2 <- meta[meta$cell_type %in% keep_types, ]
set.seed(2026)
sel_cells <- character(0)
for (ct in keep_types) {
  hi <- rownames(meta2)[meta2$cell_type == ct & meta2$ferro_group == "HighFerr"]
  lo <- rownames(meta2)[meta2$cell_type == ct & meta2$ferro_group == "LowFerr"]
  n <- min(length(hi), length(lo))
  sel_cells <- c(sel_cells, sample(hi, n), sample(lo, n))
}
meta2 <- meta2[sel_cells, ]
meta2$labels <- factor(meta2$cell_type, levels = keep_types)
meta2$samples <- factor(as.character(meta2$sample))
say("平衡抽样后每个 ferro 组细胞数：", paste(names(table(meta2$ferro_group)), table(meta2$ferro_group), sep="=", collapse=", "))
print(table(meta2$labels, meta2$ferro_group))
expr <- as.matrix(GetAssayData(o, assay = "RNA", layer = "data")[, sel_cells])

make_obj <- function(g) {
  cells <- rownames(meta2)[meta2$ferro_group == g]
  m <- meta2[cells, ]
  cc <- createCellChat(object = expr[, cells], meta = m, group.by = "labels")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", nboot = 50, seed.use = 2026)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  cc
}

cc_high <- make_obj("HighFerr"); say("HighFerr 完成")
cc_low  <- make_obj("LowFerr");  say("LowFerr 完成")
saveRDS(cc_high, "results/model/cellchat_ferro_high.rds")
saveRDS(cc_low,  "results/model/cellchat_ferro_low.rds")

# 仅保存对象；综合汇总、通路/LR 差异与作图统一由 scripts/24b_cellchat_ferro_posthoc.R 完成
say("HighFerr：", ncol(cc_high@data), "细胞，", length(cc_high@netP$pathways), "条通路")
say("LowFerr ：", ncol(cc_low@data), "细胞，", length(cc_low@netP$pathways), "条通路")
say("对象已保存：results/model/cellchat_ferro_high.rds / cellchat_ferro_low.rds")
say("下一步运行：Rscript scripts/24b_cellchat_ferro_posthoc.R")
