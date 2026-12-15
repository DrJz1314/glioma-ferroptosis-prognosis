# ============================================================
# 07_replicate_GSE50161.R
# 用途：用第三个独立队列（GSE50161）复核差异表达方向，确认前两个队列的交集不是偶然
# 前置：data/raw/GSE50161.rds、results/tables/robust_DEG.csv
# 产物：results/tables/GSE50161_DEG.csv、GSE50161_replication_check.csv
# 说明：GSE50161 含 6 类肿瘤 + 多种正常脑区，本分析只取 34 例 GBM 与 13 例正常（方案 M2 第 3 步）
# ============================================================

suppressPackageStartupMessages({ library(Biobase); library(limma) })
say <- function(...) cat(paste0(...), "\n")

es <- readRDS("data/raw/GSE50161.rds")
v  <- exprs(es); p <- pData(es)
say("矩阵：", nrow(v), " 探针 × ", ncol(v), " 样本")

# ---------- 1. 分组：GBM vs 正常脑 ----------
src <- as.character(p$source_name_ch1)
group <- ifelse(grepl("glioblastoma", src, ignore.case = TRUE), "GBM",
         ifelse(grepl("^normal brain", src, ignore.case = TRUE), "Normal", NA))
say("纳入分组："); print(table(group, useNA = "ifany"))
say("（其余 ", sum(is.na(group)), " 例为毛细胞星形/室管膜/髓母等，按方案不纳入）")
keep <- !is.na(group)
v <- v[, keep]; group <- factor(group[keep], levels = c("Normal", "GBM"))

# ---------- 2. 探针 → 基因（直接复用 GPL570 的探针注释表，避免 fData 的坑） ----------
p2g <- read.csv("results/tables/GSE4290_probe2gene.csv", stringsAsFactors = FALSE, check.names = FALSE)
map <- setNames(p2g$symbol, p2g$probe)
sym <- map[rownames(v)]                     # 每行探针对应的 symbol
ok  <- !is.na(sym) & sym != ""
say("可注释探针：", sum(ok), " / ", nrow(v))
mean_expr <- rowMeans(v, na.rm = TRUE)
ord  <- order(mean_expr, decreasing = TRUE)
pick <- ord[ok[ord]]
pick <- pick[!duplicated(sym[pick])]
v2   <- v[pick, , drop = FALSE]; rownames(v2) <- sym[pick]
say("基因级矩阵：", nrow(v2), " 基因 × ", ncol(v2), " 样本")

# ---------- 3. limma ----------
design <- model.matrix(~ 0 + group); colnames(design) <- levels(group)
fit <- lmFit(v2, design)
fit2 <- eBayes(contrasts.fit(fit, makeContrasts(GBM - Normal, levels = design)))
res <- topTable(fit2, number = Inf, sort.by = "P")
res$symbol <- rownames(res)
write.csv(res, "results/tables/GSE50161_DEG.csv", row.names = FALSE)
say("显著 DEG（|log2FC|>1, adj.P<0.05）：", sum(abs(res$logFC) > 1 & res$adj.P.Val < 0.05))

# ---------- 4. 与稳健 DEG 比对方向 ----------
rob <- read.csv("results/tables/robust_DEG.csv", stringsAsFactors = FALSE)
r501 <- res; names(r501)[names(r501) == "logFC"] <- "logFC_50161"
m <- merge(rob[, c("symbol", "logFC_chip")], r501[, c("symbol", "logFC_50161")], by = "symbol")
m$consistent <- sign(m$logFC_chip) == sign(m$logFC_50161)
say("稳健 DEG 中有 ", nrow(m), " 个能在 GSE50161 里找到；方向一致 ",
    sum(m$consistent), " 个（", round(100 * mean(m$consistent), 1), "%）")
write.csv(m, "results/tables/GSE50161_replication_check.csv", row.names = FALSE)
# 三队列都同向的子集，即“高置信 DEG”
hi <- m[m$consistent & abs(m$logFC_50161) > 0.5, ]
write.csv(hi, "results/tables/high_confidence_DEG.csv", row.names = FALSE)
say("三队列同向且 GSE50161 中 |logFC|>0.5：", nrow(hi), " 个 → high_confidence_DEG.csv")

say("")
say("---- 验收 ----")
say("1) 一致率 > 70%：说明稳健 DEG 可信；")
say("2) high_confidence_DEG.csv 就是后面 WGCNA / 三交集的首选集合。")
say("下一步：Rscript scripts/08_wgcna.R")
