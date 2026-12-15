# ============================================================
# 14_immune.R
# 用途：免疫微环境与免疫检查点（方案 M8 后半）
# 方法：① 经典标志基因集 → GSVA/ssGSEA 打分（13 个细胞群）
#       ② 免疫检查点基因表达高低风险组比较
#       ③ 免疫评分与风险评分的相关性
# 说明：CIBERSORTx / TIDE 需要网页上传，无法在本地跑；本脚本会导出可直接上传的输入矩阵
#       （results/tables/CIBERSORTx_input.txt），拿到网站结果后我再写解析脚本
# ============================================================

# msigdbr / GSVA 会往 ~/Library/Caches 写缓存，本机沙箱不允许，必须把 HOME 指到项目内
if (!dir.exists(".home")) dir.create(".home")
Sys.setenv(HOME = normalizePath(".home"))

suppressPackageStartupMessages({
  library(GSVA); library(ggplot2); library(pheatmap); library(patchwork)
})
say <- function(...) cat(paste0(...), "\n")

expr <- readRDS("data/processed/TCGA_expr.rds")
cli  <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
m    <- readRDS("results/model/cox_model.rds")

cli$OS_mon <- cli$OS / 30.44
cli$risk <- 0
for (k in seq_along(m$genes)) {
  g <- m$genes[k]
  cli$risk <- cli$risk + (as.numeric(expr[g, cli$sample]) - m$mu[g]) / m$sds[g] * m$beta[k]
}
cli$group <- factor(ifelse(cli$risk > m$cut_off, "High", "Low"), levels = c("Low", "High"))
say("样本：", nrow(cli), "；高风险 ", sum(cli$group == "High"), "，低风险 ", sum(cli$group == "Low"))

# ---------- 1. 标志基因集（Bindea/经典文献常用，写论文时按所引文献列全） ----------
markers <- list(
  "CD8+ T cell"   = c("CD8A","CD8B","GZMA","GZMB","PRF1","CD3D","CD3E"),
  "CD4+ T cell"   = c("CD4","CD3D","CD3E","IL7R","CCR7"),
  "Treg"          = c("FOXP3","IL2RA","CTLA4","TIGIT","IKZF2"),
  "NK cell"       = c("KLRD1","KLRF1","GNLY","NKG7","NCAM1"),
  "B cell"        = c("CD19","MS4A1","CD79A","CD79B","BLNK"),
  "Monocyte"      = c("CD14","LYZ","CSF1R","CD68","FCGR3A"),
  "Macrophage M1" = c("NOS2","IL1B","TNF","CXCL9","CXCL10"),
  "Macrophage M2" = c("CD163","MRC1","MSR1","TGFB1","IL10"),
  "Dendritic cell"= c("ITGAX","CD1C","LAMP3","CCR7","FLT3"),
  "Neutrophil"    = c("FCGR3B","CSF3R","S100A8","S100A9","ELANE"),
  "Mast cell"     = c("TPSAB1","CPA3","MS4A2","KIT"),
  "Endothelial"   = c("PECAM1","VWF","CDH5"),
  "Fibroblast"    = c("COL1A1","COL1A2","DCN","LUM")
)
markers <- lapply(markers, function(x) intersect(x, rownames(expr)))
say("基因集覆盖：")
for (k in names(markers)) if (length(markers[[k]]) < 3) say("  警告：", k, " 只剩 ", length(markers[[k]]), " 个基因")

mat <- expr[unique(unlist(markers)), cli$sample, drop = FALSE]
say("ssGSEA 输入矩阵：", nrow(mat), " 基因 × ", ncol(mat), " 样本")

set.seed(2026)
# GSVA ≥1.52 改了 API：先建参数对象再跑；老版本仍用 gsva(矩阵, 基因集) 的写法
if (exists("ssgseaParam")) {
  par <- ssgseaParam(exprData = mat, geneSets = markers, normalize = TRUE)
  ss <- gsva(par, verbose = FALSE)
} else {
  ss <- gsva(mat, markers, method = "ssgsea", kcdf = "Gaussian", ssgsea.norm = TRUE, verbose = FALSE)
}
score <- t(as.matrix(ss))                       # 样本 × 细胞群
write.csv(score, "results/tables/immune_scores.csv", row.names = TRUE)

# ---------- 2. 高低风险组比较 ----------
cl <- cli[match(rownames(score), cli$sample), ]
diff <- do.call(rbind, lapply(colnames(score), function(ct) {
  v_hi <- score[cl$group == "High", ct]; v_lo <- score[cl$group == "Low", ct]
  w <- suppressWarnings(wilcox.test(v_hi, v_lo))
  r <- suppressWarnings(cor.test(cl$risk, score[, ct], method = "spearman"))
  data.frame(cell_type = ct, mean_high = mean(v_hi), mean_low = mean(v_lo),
             delta = mean(v_hi) - mean(v_lo), P_wilcox = w$p.value,
             rho = as.numeric(r$estimate), P_rho = r$p.value, row.names = NULL)
}))
diff <- diff[order(diff$P_wilcox), ]
write.csv(diff, "results/tables/immune_diff.csv", row.names = FALSE)
print(head(diff, 8), digits = 3)
say("Wilcoxon P<0.05 的细胞群：", sum(diff$P_wilcox < 0.05), "/", nrow(diff))

# ---------- 2b. 校正分级/年龄/性别后的差异（免疫浸润与分级高度相关，必须校正） ----------
adj <- do.call(rbind, lapply(colnames(score), function(ct) {
  dd <- data.frame(score = score[, ct], group = cl$group, grade = cl$grade,
                   age = cl$age, sex = cl$sex)
  fit <- lm(score ~ group + grade + age + sex, data = dd)
  s <- summary(fit)$coefficients
  data.frame(cell_type = ct, beta_adj = s["groupHigh", 1], P_adj = s["groupHigh", 4], row.names = NULL)
}))
adj$P_adj <- as.numeric(adj$P_adj)
adj <- adj[order(adj$P_adj), ]
write.csv(adj, "results/tables/immune_diff_adjusted.csv", row.names = FALSE)
say("校正分级/年龄/性别后仍 P<0.05 的细胞群：", sum(adj$P_adj < 0.05), "/", nrow(adj))
print(head(adj, 5), digits = 3)

# ---------- 3. 免疫检查点 ----------
ck <- c("PDCD1","CD274","PDCD1LG2","CTLA4","LAG3","HAVCR2","TIGIT","IDO1","SIGLEC15")
ck <- intersect(ck, rownames(expr))
ck_df <- do.call(rbind, lapply(ck, function(g) {
  v <- as.numeric(expr[g, cli$sample])
  data.frame(gene = g, mean_high = mean(v[cli$group == "High"]),
             mean_low = mean(v[cli$group == "Low"]),
             P = suppressWarnings(wilcox.test(v[cli$group == "High"], v[cli$group == "Low"]))$p.value)
}))
ck_df$delta <- ck_df$mean_high - ck_df$mean_low
ck_df$P_adj <- sapply(ck, function(g) {
  v <- as.numeric(expr[g, cli$sample])
  fit <- lm(v ~ group + grade + age + sex,
            data = data.frame(v = v, group = cli$group, grade = cli$grade,
                              age = cli$age, sex = cli$sex))
  summary(fit)$coefficients["groupHigh", 4]
})
ck_df <- ck_df[order(ck_df$P), ]
write.csv(ck_df, "results/tables/immune_checkpoints.csv", row.names = FALSE)
print(ck_df, digits = 3)

# ---------- 4. 图 ----------
ord <- order(diff$delta)
long <- data.frame(sample = rep(rownames(score), times = ncol(score)),
                   cell_type = rep(colnames(score), each = nrow(score)),
                   value = as.numeric(score))
long$group <- cl$group[match(long$sample, cl$sample)]
long$cell_type <- factor(long$cell_type, levels = colnames(score)[ord])

p_box <- ggplot(long, aes(x = cell_type, y = value, fill = group)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
  scale_fill_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
  coord_flip() + labs(x = NULL, y = "ssGSEA score", title = "Immune cell infiltration by risk group") +
  theme_bw(base_size = 10) + theme(legend.position = "top", legend.title = element_blank())
png("results/figures/Immune_boxes.png", width = 1500, height = 1300, res = 150)
print(p_box); dev.off()

ann <- data.frame(Risk = cl$group, row.names = cl$sample)
png("results/figures/Immune_heatmap.png", width = 1400, height = 1200, res = 150)
pheatmap(t(scale(score)), annotation_col = ann, show_colnames = FALSE, cluster_cols = TRUE,
         annotation_colors = list(Risk = c(Low = "#2E86C1", High = "#C0392B")),
         color = colorRampPalette(c("#2E86C1", "white", "#C0392B"))(100),
         fontsize_row = 9, main = "Immune infiltration (row z-score)", silent = FALSE)
dev.off()

dp <- diff
dp$cell_type <- factor(dp$cell_type, levels = dp$cell_type[order(-abs(dp$rho))])
p_cor <- ggplot(dp, aes(x = rho, y = cell_type, fill = rho > 0)) +
  geom_col() + geom_vline(xintercept = 0) +
  scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "#2E86C1"), guide = "none") +
  labs(x = "Spearman rho vs risk score", y = NULL, title = "Correlation between immune score and risk") +
  theme_bw(base_size = 10)
png("results/figures/Immune_cor.png", width = 1400, height = 1100, res = 150)
print(p_cor); dev.off()

p_ck <- ggplot(ck_df, aes(x = reorder(gene, delta), y = delta, fill = delta > 0)) +
  geom_col() + coord_flip() + scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "#2E86C1"), guide = "none") +
  labs(x = NULL, y = "High - Low risk (log2 expression)", title = "Immune checkpoint genes") +
  theme_bw(base_size = 10)
png("results/figures/Immune_checkpoints.png", width = 1400, height = 1000, res = 150)
print(p_ck); dev.off()

# ---------- 5. 导出 CIBERSORTx / TIDE 输入 ----------
out <- as.data.frame(expr[, cli$sample])
write.table(data.frame(Gene = rownames(out), out, check.names = FALSE),
            "results/tables/CIBERSORTx_input.txt", sep = "\t", quote = FALSE, row.names = FALSE)
say("已导出 CIBERSORTx 输入矩阵：", nrow(out), " 基因 × ", ncol(out), " 样本")

say("")
say("---- 验收 ----")
say("1) 注意：免疫浸润与分级高度相关，单看组间 P 会被样本量放大；以 immune_diff_adjusted.csv 为准；")
say("2) 相关性与组间比较方向应一致（rho>0 对应 delta>0）；")
say("3) 若校正后差异消失，就如实写'差异主要由分级驱动'，这是能被审稿人接受的结论。")
say("下一步：M10 单细胞定位（GSE84465 / GSE131928）")
