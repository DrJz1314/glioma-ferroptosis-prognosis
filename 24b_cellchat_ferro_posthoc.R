.libPaths(c("Rlibs", .libPaths()))
suppressPackageStartupMessages({
  library(CellChat); library(ggplot2); library(data.table)
})
options(stringsAsFactors = FALSE)
FIGDIR <- "results/figures"
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

cc_high <- readRDS("results/model/cellchat_ferro_high.rds")
cc_low  <- readRDS("results/model/cellchat_ferro_low.rds")

lr_high <- as.data.table(subsetCommunication(cc_high, thresh = 0.05))
lr_low  <- as.data.table(subsetCommunication(cc_low,  thresh = 0.05))
say("HighFerr 显著 LR 行数：", nrow(lr_high), "；LowFerr：", nrow(lr_low))

summ <- data.frame(
  group = c("HighFerr", "LowFerr"),
  n_cells = c(ncol(cc_high@data), ncol(cc_low@data)),
  n_LR_pairs = c(nrow(lr_high), nrow(lr_low)),
  n_pathways = c(length(cc_high@netP$pathways), length(cc_low@netP$pathways)),
  total_count = c(sum(cc_high@net$count), sum(cc_low@net$count)),
  total_weight = c(sum(cc_high@net$weight), sum(cc_low@net$weight))
)
fwrite(summ, "results/tables/cellchat_ferro_group_summary.csv")
print(summ)

path_prob <- function(cc) {
  p <- apply(cc@netP$prob, 3, sum)
  data.table(pathway = names(p), prob = as.numeric(p))
}
ph <- path_prob(cc_high); pl <- path_prob(cc_low)
pd <- merge(ph, pl, by = "pathway", all = TRUE, suffixes = c("_high", "_low"))
setnames(pd, c("pathway", "prob_high", "prob_low"))
pd[is.na(prob_high), prob_high := 0][is.na(prob_low), prob_low := 0]
pd[, `:=`(diff = prob_high - prob_low, ratio = (prob_high + 1e-9) / (prob_low + 1e-9))]
setorder(pd, -diff)
fwrite(pd, "results/tables/cellchat_ferro_group_pathway.csv")
cat("Top 10 高表达于 HighFerr 的通路：\n"); print(head(pd, 10))

# LR diff
key <- c("source", "target", "ligand", "receptor", "pathway_name")
lh <- lr_high[, intersect(c(key, "prob", "pval"), names(lr_high)), with = FALSE]
ll <- lr_low[,  intersect(c(key, "prob", "pval"), names(lr_low)),  with = FALSE]
ld <- merge(lh, ll, by = key, all = TRUE, suffixes = c("_high", "_low"))
for (cl in c("prob_high", "prob_low")) if (!cl %in% names(ld)) ld[[cl]] <- 0
ld[is.na(prob_high), prob_high := 0][is.na(prob_low), prob_low := 0]
ld[, diff := prob_high - prob_low]
setorder(ld, -diff)
fwrite(ld, "results/tables/cellchat_ferro_group_LRdiff.csv")
cat("Top 10 HighFerr 更高的 LR 对：\n"); print(head(ld, 10))

# 图1 pathway diff
top_p <- rbind(head(pd[order(-diff)], 8), head(pd[order(diff)], 8))
top_p[, pathway := factor(pathway, levels = rev(pathway))]
p1 <- ggplot(top_p, aes(x = diff, y = pathway, fill = diff > 0)) +
  geom_col(width = 0.7) + geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "#2E86C1"),
                    labels = c(`TRUE` = "Higher in HighFerr", `FALSE` = "Higher in LowFerr")) +
  labs(x = "Difference in total communication probability (HighFerr - LowFerr)", y = NULL,
       title = "Top differential signaling pathways") +
  theme_bw(base_size = 11) + theme(legend.title = element_blank())
ggsave(file.path(FIGDIR, "cellchat_ferro_pathway_diff.png"), p1, width = 8, height = 5.5, dpi = 300)

# 图2 diff heatmap
dm <- cc_high@net$weight - cc_low@net$weight
dt <- as.data.table(as.table(dm)); setnames(dt, c("Source", "Target", "diff"))
p2 <- ggplot(dt, aes(Target, Source, fill = diff)) + geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", diff)), size = 3) +
  scale_fill_gradient2(low = "#2E86C1", mid = "white", high = "#C0392B", midpoint = 0) +
  labs(title = "Differential interaction strength (HighFerr - LowFerr)",
       x = "Target (receiver)", y = "Source (sender)") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(FIGDIR, "cellchat_ferro_diff_heatmap.png"), p2, width = 7, height = 6, dpi = 300)

merged <- mergeCellChat(list(HighFerr = cc_high, LowFerr = cc_low), add.names = c("HighFerr", "LowFerr"))

# 图3 rankNet
p3 <- tryCatch({
  x <- rankNet(merged, mode = "comparison", stacked = TRUE, do.stat = TRUE, return.data = TRUE,
               color.use = c("#C0392B", "#2E86C1"), font.size = 7)
  g <- if (inherits(x, "ggplot")) x else x$gg
  ggsave(file.path(FIGDIR, "cellchat_ferro_rankNet.png"), g, width = 8, height = 10, dpi = 300)
  "ok"
}, error = function(e) { say("rankNet 失败：", conditionMessage(e)); "fail" })
say("rankNet 状态：", p3)

# 图4 diff network（CellChat 返回 recordedplot，须用 replayPlot 重放；在 png 设备内绘制）
p4 <- tryCatch({
  png(file.path(FIGDIR, "cellchat_ferro_diff_network.png"), width = 2400, height = 2100, res = 300)
  x <- netVisual_diffInteraction(merged, comparison = c(1, 2), measure = "weight",
                                 weight.scale = TRUE,
                                 title.name = "Differential interaction strength (HighFerr - LowFerr)")
  if (inherits(x, "recordedplot")) replayPlot(x) else if (inherits(x, "ggplot")) print(x) else print(x)
  dev.off()
  "ok"
}, error = function(e) { try(dev.off(), silent = TRUE); say("diff network 失败：", conditionMessage(e)); "fail" })
say("diff network 状态：", p4)

# 图5 merged weight heatmap（color.heatmap 需给颜色向量，不接受 "Reds" 名称）
p5 <- tryCatch({
  x <- netVisual_heatmap(merged, measure = "weight", comparison = c(1, 2),
                         color.heatmap = c("white", "#C0392B"))
  png(file.path(FIGDIR, "cellchat_ferro_net_heatmap.png"), width = 1800, height = 1400, res = 200)
  ComplexHeatmap::draw(x)
  dev.off()
  "ok"
}, error = function(e) { try(dev.off(), silent = TRUE); say("heatmap 失败：", conditionMessage(e)); "fail" })
say("heatmap 状态：", p5)

say("完成：结果见 results/tables/cellchat_ferro_group_*.csv 与 results/figures/cellchat_ferro_*.png")
