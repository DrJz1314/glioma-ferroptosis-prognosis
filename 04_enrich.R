# ============================================================
# 04_enrich.R
# 用途：对差异基因做 GO / KEGG 富集，看“铁死亡相关功能是否被重塑”
# 前置：03_deg_limma.R 已成功
# 产物：results/tables/enrich_GO_BP.csv、enrich_KEGG.csv
#       results/figures/enrich_GO_BP_dot.png、enrich_KEGG_dot.png
# ============================================================

suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db)
  library(enrichplot); library(ggplot2)
})
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(paste0(...), "\n")

# ---------- 1. 读入差异基因 ----------
sig <- read.csv("results/tables/GSE4290_DEG_sig.csv", stringsAsFactors = FALSE)
say("读入显著差异基因：", nrow(sig), " 个")

genes <- unique(sig$symbol[!is.na(sig$symbol) & sig$symbol != ""])
ent <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
say("成功转为 Entrez ID：", nrow(ent), " / ", length(genes))

# 全基因背景（富集分析需要背景，否则结果虚高）
allres <- read.csv("results/tables/GSE4290_DEG.csv", stringsAsFactors = FALSE)
bg <- bitr(unique(allres$symbol), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# ---------- 2. GO 富集（生物学过程） ----------
go <- enrichGO(gene = ent$ENTREZID, universe = bg$ENTREZID, OrgDb = org.Hs.eg.db,
               ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05,
               qvalueCutoff = 0.2, readable = TRUE)
say("GO BP 显著条目：", nrow(as.data.frame(go)))
write.csv(as.data.frame(go), "results/tables/enrich_GO_BP.csv", row.names = FALSE)

if (nrow(as.data.frame(go)) > 0) {
  p1 <- dotplot(go, showCategory = 15) + ggtitle("GO Biological Process")
  ggsave("results/figures/enrich_GO_BP_dot.png", p1, width = 8.5, height = 6, dpi = 300)
}

# ---------- 3. KEGG 富集 ----------
kk <- enrichKEGG(gene = ent$ENTREZID, universe = bg$ENTREZID, organism = "hsa",
                 pvalueCutoff = 0.05, pAdjustMethod = "BH")
kk <- setReadable(kk, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
say("KEGG 显著通路：", nrow(as.data.frame(kk)))
write.csv(as.data.frame(kk), "results/tables/enrich_KEGG.csv", row.names = FALSE)

if (nrow(as.data.frame(kk)) > 0) {
  p2 <- dotplot(kk, showCategory = 15) + ggtitle("KEGG pathway")
  ggsave("results/figures/enrich_KEGG_dot.png", p2, width = 8.5, height = 6, dpi = 300)
}

# ---------- 4. 特别关注：铁死亡通路是否出现 ----------
ferro_kw <- c("ferroptosis", "iron", "glutathione", "lipid", "oxidative")
hit <- grepl(paste(ferro_kw, collapse = "|"), as.data.frame(go)$Description, ignore.case = TRUE)
say("")
say("GO 中与铁死亡/铁/脂质氧化相关的条目：", sum(hit), " 条")
if (sum(hit) > 0) {
  print(head(as.data.frame(go)[hit, c("Description", "GeneRatio", "p.adjust")], 10))
}
say("")
say("---- 验收 ----")
say("1) 富集条目应集中在细胞周期、免疫、细胞外基质、氧化还原等胶质瘤常见方向。")
say("2) 出现谷胱甘肽/脂质代谢/铁代谢相关条目，说明铁死亡通路确实被重塑。")
say("3) 若 GO 条目为空，多为基因数太少或背景设置问题，把报错发给助手。")
say("下一步：GSE147352（RNA-seq）做同样的差异分析，然后取交集。")
