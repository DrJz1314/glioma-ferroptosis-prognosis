# ============================================================
# 06_intersect.R
# 用途：把 GSE4290（芯片，symbol）与 GSE147352（RNA-seq，Ensembl）的 DEG 取“方向一致”的交集
#       → 稳健差异基因（方案 M2 第 2 步）
# 前置：results/tables/GSE4290_DEG.csv、results/tables/GSE147352_DEG.csv
# 产物：results/tables/robust_DEG.csv、robust_DEG_both.csv（含两队列 logFC）
#       results/figures/robust_DEG_venn.png
# ============================================================

suppressPackageStartupMessages({
  library(org.Hs.eg.db); library(VennDiagram); library(grid)
})
say <- function(...) cat(paste0(...), "\n")

# ---------- 1. 读两个 DEG 表 ----------
a <- read.csv("results/tables/GSE4290_DEG.csv", stringsAsFactors = FALSE)
b <- read.csv("results/tables/GSE147352_DEG.csv", stringsAsFactors = FALSE)
say("GSE4290 行数：", nrow(a), "；GSE147352 行数：", nrow(b))

# ---------- 2. RNA-seq 的 Ensembl ID 转 symbol（去掉版本号后缀） ----------
b$ens <- sub("\\..*$", "", b$symbol)
map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(b$ens),
                                              keytype = "ENSEMBL", columns = "SYMBOL"))
map <- map[!is.na(map$SYMBOL), ]
b$sym <- map$SYMBOL[match(b$ens, map$ENSEMBL)]
say("Ensembl → symbol 成功映射：", sum(!is.na(b$sym)), " / ", nrow(b))
b <- b[!is.na(b$sym), ]
# 同一 symbol 多条转录本：取 |logFC| 最大的一条
b <- b[order(-abs(b$logFC)), ]
b <- b[!duplicated(b$sym), ]

# ---------- 3. 显著集 ----------
sigA <- subset(a, abs(logFC) > 1 & adj.P.Val < 0.05)
sigB <- subset(b, abs(logFC) > 1 & adj.P.Val < 0.05)
say("显著 DEG：GSE4290 = ", nrow(sigA), "（", sum(sigA$logFC > 0), " 上调）；GSE147352 = ",
    nrow(sigB), "（", sum(sigB$logFC > 0), " 上调）")

# ---------- 4. 取交集并检查方向 ----------
common <- intersect(sigA$symbol, sigB$sym)
say("两队列都显著：", length(common), " 个")
mg <- merge(sigA[, c("symbol", "logFC", "adj.P.Val")], sigB[, c("sym", "logFC", "adj.P.Val")],
            by.x = "symbol", by.y = "sym", suffixes = c("_chip", "_rna"))
mg$direction_consistent <- sign(mg$logFC_chip) == sign(mg$logFC_rna)
say("方向一致：", sum(mg$direction_consistent), "（",
    round(100 * mean(mg$direction_consistent), 1), "%）")
rob <- mg[mg$direction_consistent, ]
rob <- rob[order(-abs(rob$logFC_chip)), ]
write.csv(rob, "results/tables/robust_DEG.csv", row.names = FALSE)
write.csv(mg, "results/tables/robust_DEG_both.csv", row.names = FALSE)

# 只在芯片显著的方向一致基因（放宽到 P<0.05 而非 adj.P，作为“趋势一致”的补充集合）
siggA <- subset(a, abs(logFC) > 1 & adj.P.Val < 0.05)
trendB <- subset(b, abs(logFC) > 0.5 & P.Value < 0.05)
tre <- merge(siggA[, c("symbol", "logFC")], trendB[, c("sym", "logFC")],
             by.x = "symbol", by.y = "sym", suffixes = c("_chip", "_rna"))
tre <- tre[sign(tre$logFC_chip) == sign(tre$logFC_rna), ]
write.csv(tre, "results/tables/robust_DEG_relaxed.csv", row.names = FALSE)
say("（补充）芯片显著 + RNA-seq 同向趋势：", nrow(tre), " 个 → robust_DEG_relaxed.csv")

# ---------- 5. 一致性总览：两队列全部基因的方向一致率 ----------
allm <- merge(a[, c("symbol", "logFC", "adj.P.Val")], b[, c("sym", "logFC")],
              by.x = "symbol", by.y = "sym", suffixes = c("_chip", "_rna"))
conc <- mean(sign(allm$logFC_chip) == sign(allm$logFC_rna), na.rm = TRUE)
say("全部可比基因（", nrow(allm), " 个）方向一致率：", round(100 * conc, 1), "%")
say("提示：整体一致率 > 70% 说明两队列可比；显著基因的交集一致率通常更高。")

# ---------- 6. Venn 图 ----------
png("results/figures/robust_DEG_venn.png", width = 1400, height = 1200, res = 150)
draw.pairwise.venn(
  area1 = nrow(sigA), area2 = nrow(sigB), cross.area = length(common),
  category = c(paste0("GSE4290\n(", nrow(sigA), ")"),
               paste0("GSE147352\n(", nrow(sigB), ")")),
  fill = c("#2E86C1", "#C0392B"), alpha = c(0.5, 0.5), lty = "blank",
  cex = 1.2, cat.cex = 1.1, cat.pos = c(-35, 35), cat.dist = c(0.07, 0.07),
  scaled = FALSE, ind = FALSE, margin = 0.08
)
grid.text(paste0("Direction-consistent: ", nrow(rob)), x = 0.5, y = 0.06, gp = gpar(cex = 1.2, fontface = "bold"))
dev.off()

say("")
say("---- 验收 ----")
say("1) 交集规模：几百到两千之间比较理想；若 < 100，说明两队列差异太大，需要回查注释或平台。")
say("2) 方向一致率 > 80%：说明处理正确（若 < 50%，多半是基因 ID 或分组搞反了）。")
say("3) robust_DEG.csv 就是后面 WGCNA 交集要用的“稳健 DEG”。")
say("下一步：Rscript scripts/07_replicate_GSE50161.R")
