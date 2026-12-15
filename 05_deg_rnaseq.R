# ============================================================
# 05_deg_rnaseq.R
# 用途：GSE147352（RNA-seq，DESeq 标准化 counts）差异表达，作为 GSE4290 芯片结果的独立复核
# 前置：data/raw/GSE147352/GSE147352_DESeq_normalized_counts.csv.gz
#       data/raw/GSE147352_series_matrix.txt.gz（样本注释）
# 产物：results/tables/GSE147352_DEG.csv / _sig.csv
#       results/figures/GSE147352_volcano.png
# 说明：GEO 提供的是 DESeq 标准化后的 counts（非整数），不能再跑 DESeq2；
#       统一 log2(x+1) 后用 limma + trend（等价于对 log 强度做经验贝叶斯），
#       这与方案 M2 中“RNA-seq 用 limma-voom 或 log 变换后 limma”的表述一致。
# ============================================================

suppressPackageStartupMessages({ library(limma); library(ggplot2); library(ggrepel) })
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(paste0(...), "\n")

# ---------- 1. 读 counts ----------
cnt <- read.csv(gzfile("data/raw/GSE147352/GSE147352_DESeq_normalized_counts.csv.gz"),
                row.names = 1, check.names = FALSE)
say("原始计数矩阵：", nrow(cnt), " 行 × ", ncol(cnt), " 样本")
cnt <- as.matrix(cnt)
cnt <- cnt[rowSums(cnt) > 0, ]
say("去掉全零行后：", nrow(cnt), " 行")

# ---------- 2. 读样本注释（series matrix） ----------
sm <- readLines(gzfile("data/raw/GSE147352_series_matrix.txt.gz"))
grab <- function(key) {
  ln <- grep(paste0("^!Sample_", key), sm, value = TRUE)
  if (!length(ln)) return(NULL)
  v <- strsplit(ln, "\t")[[1]][-1]
  gsub('^"|"$', "", v)
}
title <- grab("title")
# characteristics 行是“参差不齐”的：tissue type 分散在多行里（正常在前 15 列，
# 肿瘤在后面几行），不能只取第一条匹配行 —— 逐样本在多行中查找 tissue type。
ch_lines <- grep("^!Sample_characteristics_ch1", sm, value = TRUE)
ch_mat <- lapply(ch_lines, function(l) {
  v <- strsplit(l, "\t")[[1]][-1]; gsub('^"|"$', "", v)
})
n_s <- length(title)
tissue <- rep(NA_character_, n_s)
for (i in seq_len(n_s)) {
  cand <- vapply(ch_mat, function(v) if (length(v) >= i) v[i] else NA_character_, character(1))
  hit <- grep("^tissue type:", cand, value = TRUE)
  if (length(hit)) tissue[i] <- sub("^tissue type:\\s*", "", hit[1])
}
ann <- data.frame(title = title, tissue = tissue, stringsAsFactors = FALSE)
ann$group <- ifelse(grepl("normal", ann$tissue, ignore.case = TRUE), "Normal",
             ifelse(grepl("glioblastoma", ann$tissue, ignore.case = TRUE), "GBM",
             ifelse(grepl("lower grade|low grade|astrocytoma|oligodendroglioma", ann$tissue, ignore.case = TRUE), "LGG", NA)))
cat("注释分组：\n"); print(table(ann$group, useNA = "ifany"))

# ---------- 3. 对齐样本 ----------
idx <- match(colnames(cnt), ann$title)
group <- ann$group[idx]
keep  <- !is.na(group)
say("可分组样本：", sum(keep), " / ", ncol(cnt))
cnt <- cnt[, keep, drop = FALSE]; group <- factor(group[keep], levels = c("Normal", "GBM", "LGG"))

# ---------- 4. limma（log 变换 + trend） ----------
lg <- log2(cnt + 1)
design <- model.matrix(~ 0 + group); colnames(design) <- levels(group)
fit <- lmFit(lg, design)
cm  <- makeContrasts(GBM - Normal, LGG - Normal, GBM - LGG, levels = design)
fit2 <- eBayes(contrasts.fit(fit, cm), trend = TRUE, robust = TRUE)

res <- topTable(fit2, coef = "GBM - Normal", number = Inf, sort.by = "P")
res$symbol <- rownames(res)
say("GBM vs Normal：检验 ", nrow(res), " 个基因；P<0.05 = ", sum(res$P.Value < 0.05),
    "；|logFC|>1 且 adj.P<0.05 = ", sum(abs(res$logFC) > 1 & res$adj.P.Val < 0.05))
# 给差异表补一列基因符号，方便后续作图与补充材料（Ensembl → SYMBOL）
suppressPackageStartupMessages(library(org.Hs.eg.db))
ens <- sub("\\..*$", "", res$symbol)
mp <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(ens),
                                             keytype = "ENSEMBL", columns = "SYMBOL"))
res$symbol_name <- mp$SYMBOL[match(ens, mp$ENSEMBL)]
say("Ensembl → symbol 成功映射：", sum(!is.na(res$symbol_name)), " / ", nrow(res))
write.csv(res, "results/tables/GSE147352_DEG.csv", row.names = FALSE)

sig <- subset(res, abs(logFC) > 1 & adj.P.Val < 0.05)
sig <- sig[order(-abs(sig$logFC)), ]
say("显著差异基因：", nrow(sig), "（上调 ", sum(sig$logFC > 0), "，下调 ", sum(sig$logFC < 0), "）")
write.csv(sig, "results/tables/GSE147352_DEG_sig.csv", row.names = FALSE)

# LGG vs Normal 也存一份，后面做“分级趋势”时用
res_lgg <- topTable(fit2, coef = "LGG - Normal", number = Inf, sort.by = "P")
res_lgg$symbol <- rownames(res_lgg)
write.csv(res_lgg, "results/tables/GSE147352_DEG_LGGvsNormal.csv", row.names = FALSE)

# ---------- 5. 火山图 ----------
res$change <- "NS"
res$change[res$adj.P.Val < 0.05 & res$logFC >  1] <- "Up"
res$change[res$adj.P.Val < 0.05 & res$logFC < -1] <- "Down"
res$change <- factor(res$change, levels = c("Up", "Down", "NS"))
lab <- rbind(head(subset(res, change == "Up")[order(-subset(res, change == "Up")$logFC), ], 10),
             head(subset(res, change == "Down")[order(subset(res, change == "Down")$logFC), ], 10))

p <- ggplot(res, aes(logFC, -log10(adj.P.Val), color = change)) +
  geom_point(size = 0.7, alpha = 0.7) +
  scale_color_manual(values = c(Up = "#C0392B", Down = "#2E86C1", NS = "grey75")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_text_repel(data = lab, aes(label = symbol), size = 3, max.overlaps = 30, show.legend = FALSE) +
  labs(x = "log2 fold change (GBM / Normal)", y = "-log10 (adjusted P)",
       title = "GSE147352: GBM vs normal") +
  theme_bw(base_size = 12) + theme(legend.title = element_blank()) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
ggsave("results/figures/GSE147352_volcano.png", p, width = 7, height = 6, dpi = 300)

say("")
say("---- 验收 ----")
say("1) DEG 数量与 GSE4290 同一量级（几百到几千）；")
say("2) 上调/下调方向与 GSE4290 大体一致（06_intersect.R 会给出一致率）；")
say("3) 若一致率 < 70%，先查基因 ID 匹配（芯片用 symbol，这里用 ENSG）。")
say("下一步：Rscript scripts/06_intersect.R")
