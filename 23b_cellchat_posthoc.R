#!/usr/bin/env Rscript
# 23b: CellChat 后处理（不重跑置换）：centrality + 正确的通路信息流 + 作图
lib <- "Rlibs"; if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages({ library(CellChat); library(ggplot2); library(ComplexHeatmap) })
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
cellchat <- readRDS("results/model/cellchat_GSE84465.rds")
labels <- cellchat@idents
net <- cellchat@net
path <- cellchat@netP$pathways
prob_arr <- cellchat@netP$prob   # [source, target, pathway]
say("prob 维度：", paste(dim(prob_arr), collapse = "x"), "；通路数：", length(path))

# 1. 核心 centrality
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
saveRDS(cellchat, "results/model/cellchat_GSE84465.rds")

# 2. 通路信息流：对 source、target 求和（按第 3 维）
info_flow <- apply(prob_arr, 3, sum)
if (is.null(names(info_flow)) || any(!nzchar(names(info_flow)))) names(info_flow) <- path
info <- data.frame(pathway = names(info_flow), prob_sum = as.numeric(info_flow), stringsAsFactors = FALSE)
info <- info[order(-info$prob_sum), ]
write.csv(info, "results/tables/cellchat_pathway_infoflow.csv", row.names = FALSE)
say("Top10 通路：", paste(head(info$pathway, 10), collapse = ", "))

# 3. 信号角色图
p_sc <- netAnalysis_signalingRole_scatter(cellchat)
ggsave("results/figures/cellchat_signaling_role_scatter.png", p_sc, width = 7, height = 6, dpi = 300)

ht_out <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", width = 8, height = 12)
png("results/figures/cellchat_signaling_role_outgoing.png", width = 1500, height = 2100, res = 160)
draw(ht_out); dev.off()
ht_in <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", width = 8, height = 12)
png("results/figures/cellchat_signaling_role_incoming.png", width = 1500, height = 2100, res = 160)
draw(ht_in); dev.off()

# 4. 通路信息流条形图（top20）
info_top <- head(info, 20)
p_bar <- ggplot(info_top, aes(x = prob_sum, y = reorder(pathway, prob_sum))) +
  geom_col(fill = "#2E86C1") +
  labs(x = "Total communication probability", y = NULL,
       title = "Top 20 communication pathways (GSE84465)") +
  theme_bw(base_size = 11)
ggsave("results/figures/cellchat_pathway_infoflow.png", p_bar, width = 8, height = 7, dpi = 300)

# 5. top3 通路气泡图
top3 <- head(path[order(match(path, info$pathway))], 3)
say("top3: ", paste(top3, collapse = ", "))
p_bub <- tryCatch(netVisual_bubble(cellchat, signaling = top3, remove.isolate = TRUE, angle.x = 90),
                  error = function(e) { say("bubble 失败：", conditionMessage(e)); NULL })
if (!is.null(p_bub)) ggsave("results/figures/cellchat_top3_bubble.png", p_bub, width = 12, height = 8, dpi = 200)

# 6. 核心基因相关互作汇总
comm <- read.csv("results/tables/cellchat_LR_pairs.csv", check.names = FALSE)
core <- c("KIF20A", "TIMP1", "CAPG", "HOTAIR", "STEAP3", "GALNT14", "GLS2")
hit <- rep(FALSE, nrow(comm))
for (nm in c("ligand", "receptor", "agonist", "antagonist", "co_A_receptor", "co_I_receptor")) {
  if (nm %in% names(comm)) hit <- hit | grepl("(^|_)(KIF20A|TIMP1|CAPG|HOTAIR|STEAP3|GALNT14|GLS2)($|_)", comm[[nm]])
}
core_pairs <- comm[hit, , drop = FALSE]
write.csv(core_pairs, "results/tables/cellchat_core_gene_pairs.csv", row.names = FALSE)
if (nrow(core_pairs)) {
  agg <- aggregate(prob ~ ligand + receptor + pathway_name + source + target, data = core_pairs, FUN = sum)
  agg <- agg[order(-agg$prob), ]
  write.csv(agg, "results/tables/cellchat_core_gene_agg.csv", row.names = FALSE)
  say("核心基因 LR 行数：", nrow(core_pairs), "；汇总行：", nrow(agg))
  say("涉及核心基因的配体/受体：", paste(sort(unique(c(core_pairs$ligand, core_pairs$receptor))), collapse = ", "))
}
say("完成 23b")
