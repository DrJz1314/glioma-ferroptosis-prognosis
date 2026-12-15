# 23_cellchat.R
# 目的：用 GSE84465（GSE84465_seurat.rds，3542 细胞、6 类细胞）运行 CellChat，推断细胞通讯并提取通路/配受体表。
suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(ggplot2)
  library(ComplexHeatmap)
  library(future)
})
options(future.globals.maxSize = 4 * 1024^3)
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), " ", paste0(...), "\n", sep = "")

o <- readRDS("data/processed/GSE84465_seurat.rds")
say("细胞数：", ncol(o), "；基因数：", nrow(o))
print(table(o$cell_type))
labels <- as.character(o$cell_type)
meta <- data.frame(labels = labels, samples = factor(as.character(o$sample)),
                   ferroptosis = as.numeric(o$Ferroptosis1),
                   row.names = colnames(o), stringsAsFactors = FALSE)

data.input <- GetAssayData(o, assay = "RNA", layer = "data")
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
future::plan("multisession", workers = 2)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean", nboot = 100, seed.use = 2026)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

saveRDS(cellchat, "results/model/cellchat_GSE84465.rds")
say("保存 cellchat 对象")

# 汇总
net <- cellchat@net
n_int <- sum(net$count)
w_int <- sum(net$weight)
path <- cellchat@netP$pathways
prob_arr <- cellchat@netP$prob
dim_prob <- paste(dim(prob_arr), collapse = "x")
info_flow <- apply(prob_arr, 1, sum)
if (is.null(names(info_flow)) || any(!nzchar(names(info_flow)))) names(info_flow) <- path
info <- data.frame(pathway = names(info_flow), prob_sum = as.numeric(info_flow),
                   stringsAsFactors = FALSE)
info <- info[order(-info$prob_sum), ]
write.csv(info, "results/tables/cellchat_pathway_infoflow.csv", row.names = FALSE)

# 显著 LR 对
comm <- tryCatch(subsetCommunication(cellchat, thresh = 0.05), error = function(e) {
  say("subsetCommunication 失败：", conditionMessage(e)); NULL })
if (!is.null(comm)) {
  write.csv(comm, "results/tables/cellchat_LR_pairs.csv", row.names = FALSE)
  say("LR 互作行数：", nrow(comm), "；p<0.05 行：", sum(comm$pval < 0.05, na.rm = TRUE))
  core <- c("KIF20A", "TIMP1", "CAPG", "HOTAIR", "STEAP3", "GALNT14", "GLS2")
  hit <- rep(FALSE, nrow(comm))
  for (nm in c("ligand", "receptor", "agonist", "antagonist", "co_A_receptor", "co_I_receptor")) {
    if (nm %in% names(comm)) hit <- hit | comm[[nm]] %in% core
  }
  # ligand/receptor 可能是 "TIMP1" 或 "TIMP1_MMP9" 等复合名
  for (nm in c("ligand", "receptor", "agonist", "antagonist", "co_A_receptor", "co_I_receptor")) {
    if (nm %in% names(comm)) hit <- hit | grepl("(^|_)(KIF20A|TIMP1|CAPG|HOTAIR|STEAP3|GALNT14|GLS2)($|_)",
                                                comm[[nm]])
  }
  core_pairs <- comm[hit, , drop = FALSE]
  write.csv(core_pairs, "results/tables/cellchat_core_gene_pairs.csv", row.names = FALSE)
  say("涉及核心基因的 LR 行数：", nrow(core_pairs))
}

# 计数/权重矩阵
write.csv(data.frame(source = rownames(net$count), net$count, check.names = FALSE),
          "results/tables/cellchat_net_count.csv", row.names = FALSE)
write.csv(data.frame(source = rownames(net$weight), net$weight, check.names = FALSE),
          "results/tables/cellchat_net_weight.csv", row.names = FALSE)

# 图
groupSize <- as.numeric(table(labels)[colnames(net$weight)])
png("results/figures/cellchat_net_weight.png", width = 1500, height = 1300, res = 180)
netVisual_circle(net$weight, vertex.weight = groupSize, weight.scale = TRUE, label.edge = FALSE,
                 title.name = "Interaction strength (weight)")
dev.off()
png("results/figures/cellchat_net_count.png", width = 1500, height = 1300, res = 180)
netVisual_circle(net$count, vertex.weight = groupSize, weight.scale = TRUE, label.edge = FALSE,
                 title.name = "Number of interactions (count)")
dev.off()

p_hm <- tryCatch(netVisual_heatmap(cellchat, measure = "weight", color.heatmap = "Reds"),
                 error = function(e) { say("heatmap 失败：", conditionMessage(e)); NULL })
if (!is.null(p_hm)) {
  png("results/figures/cellchat_net_heatmap.png", width = 1400, height = 1100, res = 180)
  draw(p_hm)
  dev.off()
}

p_sc <- tryCatch(netAnalysis_signalingRole_scatter(cellchat, signaling = c("outgoing", "incoming")),
                 error = function(e) { say("scatter 失败：", conditionMessage(e)); NULL })
if (!is.null(p_sc)) ggsave("results/figures/cellchat_signaling_role_scatter.png", p_sc,
                           width = 7, height = 6, dpi = 300)

ht_out <- tryCatch(netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", width = 8, height = 12),
                   error = function(e) { say("out heatmap 失败：", conditionMessage(e)); NULL })
if (!is.null(ht_out)) {
  png("results/figures/cellchat_signaling_role_outgoing.png", width = 1500, height = 2100, res = 160)
  draw(ht_out)
  dev.off()
}
ht_in <- tryCatch(netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", width = 8, height = 12),
                  error = function(e) { say("in heatmap 失败：", conditionMessage(e)); NULL })
if (!is.null(ht_in)) {
  png("results/figures/cellchat_signaling_role_incoming.png", width = 1500, height = 2100, res = 160)
  draw(ht_in)
  dev.off()
}

# 通路信息流条形图
info_top <- head(info, 20)
p_bar <- ggplot(info_top, aes(x = prob_sum, y = reorder(pathway, prob_sum))) +
  geom_col(fill = "#2E86C1") +
  labs(x = "Total communication probability", y = NULL,
       title = "Top 20 communication pathways (GSE84465)") +
  theme_bw(base_size = 11)
ggsave("results/figures/cellchat_pathway_infoflow.png", p_bar, width = 8, height = 7, dpi = 300)

# top 通路的 bubble
if (length(path) >= 3) {
  top3 <- head(path, 3)
  p_bub <- tryCatch(netVisual_bubble(cellchat, signaling = top3, remove.isolate = TRUE, angle.x = 90),
                    error = function(e) { say("bubble 失败：", conditionMessage(e)); NULL })
  if (!is.null(p_bub)) ggsave("results/figures/cellchat_top3_bubble.png", p_bub, width = 12, height = 8, dpi = 200)
}

summary <- data.frame(
  n_cells = ncol(cellchat@data.signaling),
  n_celltypes = length(unique(labels)),
  n_LR_significant = if (!is.null(comm)) sum(comm$pval < 0.05, na.rm = TRUE) else NA,
  n_interactions_count_sum = n_int,
  interaction_weight_sum = w_int,
  n_pathways = length(path),
  top_pathways = paste(head(info$pathway, 10), collapse = ";"),
  prob_dim = dim_prob,
  stringsAsFactors = FALSE)
write.csv(summary, "results/tables/cellchat_summary.csv", row.names = FALSE)
print(summary)
print(head(info, 15))
say("完成：结果见 results/tables/cellchat_*.csv 与 results/figures/cellchat_*.png")
