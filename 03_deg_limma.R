# ============================================================
# 03_deg_limma.R
# 用途：GSE4290 差异表达分析（肿瘤 vs 正常），出火山图与热图
# 前置：02_qc_chip.R 已成功
# 产物：results/tables/GSE4290_DEG.csv
#       results/tables/GSE4290_DEG_sig.csv（显著差异基因）
#       results/figures/GSE4290_volcano.png、GSE4290_heatmap.png
# ============================================================

suppressPackageStartupMessages({
  library(limma); library(ggplot2); library(pheatmap)
})
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(paste0(...), "\n")

# ---------- 1. 读入 ----------
e2 <- readRDS("data/processed/GSE4290_expr.rds")
es <- readRDS("data/raw/GSE4290.rds")
p  <- Biobase::pData(es)
say("矩阵：", nrow(e2), " 基因 × ", ncol(e2), " 样本")

# ---------- 2. 构造分组（关键一步，务必核对） ----------
# 分组来自 02b 的注释表：GSE4290 的“正常”是癫痫手术对照（epilepsy patient），
# 用关键字 grep 正常/肿瘤会全部漏掉，所以这里必须读表。
ph <- utils::read.csv("data/processed/GSE4290_pheno.csv", stringsAsFactors = FALSE)
idx <- match(colnames(e2), ph$sample)
group <- ph$group[idx]
group[group == "Exclude"] <- NA          # 4 例无诊断，按方案剔除
group[group == "Glioma"]  <- "Tumor"
say("用于分组的字段：data/processed/GSE4290_pheno.csv（来自 source_name_ch1 + 诊断）")

# 打印对照表：让用户肉眼确认分组是否正确
tab <- data.frame(sample = colnames(e2), source = ph$source[idx], group = group)
print(head(tab, 10))
say("分组计数："); print(table(group, useNA = "ifany"))
if (any(is.na(group))) {
  warning("有 ", sum(is.na(group)), " 个样本无法自动分组，将剔除；如需保留请手工指定")
  keep <- !is.na(group)
  e2 <- e2[, keep]; group <- group[keep]
}

# ---------- 3. limma 差异分析（三行核心） ----------
group <- factor(group, levels = c("Normal", "Tumor"))  # Normal 为参照
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
fit  <- lmFit(e2, design)
contr <- makeContrasts(Tumor - Normal, levels = design)
fit2 <- contrasts.fit(fit, contr)
fit2 <- eBayes(fit2)

res <- topTable(fit2, number = Inf, sort.by = "P")
res$symbol <- rownames(res)
say("差异分析完成，共检验 ", nrow(res), " 个基因")
say("P<0.05 的基因数：", sum(res$P.Value < 0.05))
say("|logFC|>1 且 adj.P<0.05 的基因数：", sum(abs(res$logFC) > 1 & res$adj.P.Val < 0.05))

write.csv(res, "results/tables/GSE4290_DEG.csv", row.names = FALSE)

# ---------- 4. 显著差异基因 ----------
sig <- subset(res, abs(logFC) > 1 & adj.P.Val < 0.05)
sig <- sig[order(-abs(sig$logFC)), ]
say("显著差异基因：", nrow(sig), " 个（上调 ", sum(sig$logFC > 0), "，下调 ", sum(sig$logFC < 0), "）")
write.csv(sig, "results/tables/GSE4290_DEG_sig.csv", row.names = FALSE)
say("上调 top10：", paste(head(sig$symbol[sig$logFC > 0], 10), collapse = ", "))
say("下调 top10：", paste(head(sig$symbol[sig$logFC < 0], 10), collapse = ", "))

# ---------- 5. 火山图 ----------
res$change <- "NS"
res$change[res$adj.P.Val < 0.05 & res$logFC >  1] <- "Up"
res$change[res$adj.P.Val < 0.05 & res$logFC < -1] <- "Down"
res$change <- factor(res$change, levels = c("Up", "Down", "NS"))

lab <- rbind(head(subset(res, change == "Up")[order(-subset(res, change == "Up")$logFC), ], 10),
             head(subset(res, change == "Down")[order(subset(res, change == "Down")$logFC), ], 10))

p1 <- ggplot(res, aes(logFC, -log10(adj.P.Val), color = change)) +
  geom_point(size = 0.7, alpha = 0.7) +
  scale_color_manual(values = c(Up = "#C0392B", Down = "#2E86C1", NS = "grey75")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  ggrepel::geom_text_repel(data = lab, aes(label = symbol), size = 3,
                           max.overlaps = 30, show.legend = FALSE) +
  labs(x = "log2 fold change (Tumor / Normal)", y = "-log10 (adjusted P)",
       title = "GSE4290: glioma vs normal") +
  theme_bw(base_size = 12) +
  theme(legend.title = element_blank()) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
ggsave("results/figures/GSE4290_volcano.png", p1, width = 7, height = 6, dpi = 300)

# ---------- 6. 热图（top 50 差异基因） ----------
top50 <- head(sig$symbol, 50)
mat <- e2[top50, , drop = FALSE]
ann <- data.frame(Group = group, row.names = colnames(mat))
pheatmap(mat, scale = "row", annotation_col = ann,
         show_colnames = FALSE, cluster_cols = TRUE, fontsize_row = 8,
         color = colorRampPalette(c("#2E86C1", "white", "#C0392B"))(100),
         main = "Top 50 differential genes (row z-score)",
         filename = "results/figures/GSE4290_heatmap.png", width = 8, height = 9)

say("")
say("---- 验收 ----")
say("1) 显著基因数应在几百到几千之间；若为 0，检查分组字段是否取对。")
say("2) 火山图左右分布是否合理？若几乎全上调，可能两组标签反了。")
say("3) 热图两侧（Tumor / Normal）颜色块是否分明？")
say("下一步：运行 scripts/04_enrich.R")
