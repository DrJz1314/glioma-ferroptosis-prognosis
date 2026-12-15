# ============================================================
# 17_perturb.R
# 用途：M11 铁死亡扰动验证（核心基因是否真的"跟着铁死亡走"）
# 数据：
#   GSE243848  8 例 GSC × {常氧, 低氧} × {DMSO, RSL3 3uM 24h}，DESeq2 归一化计数
#   GSE273549  同实验室同实验的 5 例 GSC 子集（r≈0.997，属技术重复，**不是独立验证**）
#   GSE274090  U251MG 放疗抵抗 vs 对照（3 vs 3）；放疗抵抗背景 shIFI16 vs shNC（3 vs 3）
# 方法：
#   ① GSE243848 按"同一 GSC 株"配对，做 3 个对比（RSL3@常氧、RSL3@低氧、低氧@对照）
#   ② 每个基因得 log2FC(delta) 与配对 t 检验 P，BH 校正
#   ③ 先验方向 = 该基因在 bulk 肿瘤 vs 正常 的方向（robust_DEG.csv 的 logFC_chip）
#      响应与先验同向且显著记 +1，反向显著记 -1，不显著记 0，汇总为"扰动响应一致性"
#   ④ 同时检查经典铁死亡标志（CHAC1 上调、GPX4/SLC7A11 变化）确认扰动确实起效
# ============================================================

if (!dir.exists(".home")) dir.create(".home")
Sys.setenv(HOME = normalizePath(".home"))
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(pheatmap); library(patchwork)
})
set.seed(2026)
say <- function(...) cat(paste0(...), "\n")

core <- c("KIF20A","TIMP1","CAPG","HOTAIR","STEAP3","GALNT14","GLS2")
markers <- c("GPX4","SLC7A11","CHAC1","HMOX1","FTH1","SLC40A1","ACSL4","LPCAT3","NFE2L2","IFI16")
ferrdb <- read.csv("data/metadata/ferrdb_gene_set.csv", stringsAsFactors = FALSE)
ferrdb_genes <- unique(ferrdb$Symbol)
bulk <- read.csv("results/tables/robust_DEG.csv", stringsAsFactors = FALSE)
prior <- setNames(sign(bulk$logFC_chip), bulk$symbol)
say("FerrDb 基因集：", length(ferrdb_genes), " 个基因")
say("核心基因的 bulk 肿瘤方向：")
print(data.frame(gene = core, bulk_logFC_sign = prior[core], row.names = NULL))

# ---------- 通用：配对 delta ----------
paired_delta <- function(logmat, num_cols, den_cols) {
  stopifnot(length(num_cols) == length(den_cols))
  d <- logmat[, num_cols, drop = FALSE] - logmat[, den_cols, drop = FALSE]
  nm <- rowMeans(d); s <- apply(d, 1, sd)
  n <- ncol(d)
  t <- ifelse(is.na(s) | s == 0, 0, nm / (s / sqrt(n)))
  df <- n - 1
  p <- 2 * pt(-abs(t), df)
  out <- data.frame(gene = rownames(logmat), delta = nm, t = t, P = p,
                    P_adj = p.adjust(p, "BH"), row.names = NULL)
  attr(out, "delta_by_line") <- d
  out
}

# ============================================================
# 一、GSE243848（主数据：8 例 GSC，2×2）
# ============================================================
raw <- fread("data/raw/perturb/GSE243848_norm.txt.gz")
raw <- raw[!is.na(gene_Ensembl) & gene_Ensembl != "", ]
# 同符号多行时保留平均表达最高的一行
ord <- order(rowMeans(as.matrix(raw[, 4:35]), na.rm = TRUE), decreasing = TRUE)
raw <- raw[ord, ]
raw <- raw[!duplicated(raw$gene_Ensembl), ]
mat <- as.matrix(raw[, 4:35]); rownames(mat) <- raw$gene_Ensembl
storage.mode(mat) <- "double"
mat <- log2(mat + 1)
say("GSE243848：", nrow(mat), " 基因 × ", ncol(mat), " 样本")

lines <- c("G44","G146","G157","G816","G33","G34","G62","G88")
mk <- function(trt, hyp) {
  ids <- paste0(lines, "_", trt, if (hyp) "_H" else "")
  stopifnot(all(ids %in% colnames(mat)))
  ids
}
cmp_243 <- list(
  "RSL3_常氧" = list(num = mk("treat", FALSE), den = mk("ctr", FALSE)),
  "RSL3_低氧" = list(num = mk("treat", TRUE),  den = mk("ctr", TRUE)),
  "低氧_对照" = list(num = mk("ctr", TRUE),    den = mk("ctr", FALSE))
)
res_243 <- lapply(cmp_243, function(z) {
  num_cols <- z$num; den_cols <- z$den
  d <- mat[, num_cols] - mat[, den_cols]
  n <- ncol(d); mu <- rowMeans(d); s <- apply(d, 1, sd)
  t <- ifelse(is.na(s) | s == 0, 0, mu / (s / sqrt(n)))
  p <- 2 * pt(-abs(t), n - 1)
  data.frame(gene = rownames(d), delta = mu, t = t, P = p,
             P_adj = p.adjust(p, "BH"), row.names = NULL)
})
say("\n== GSE243848 核心基因（配对，n=8）==")
for (nm in names(res_243)) {
  say("-- ", nm)
  print(res_243[[nm]][res_243[[nm]]$gene %in% core, ], digits = 3)
}
say("\n== 经典铁死亡标志（确认扰动起效）==")
print(do.call(rbind, lapply(names(res_243), function(nm) {
  x <- res_243[[nm]]; x <- x[x$gene %in% setdiff(markers, "IFI16"), ]
  x$contrast <- nm; x
})), digits = 3)

# FerrDb 基因集整体是否移动
fd <- res_243[["RSL3_常氧"]]
in_fd <- fd$gene %in% ferrdb_genes
say("\nFerrDb 基因集在 RSL3@常氧 的移动：")
say("  FerrDb 基因平均 delta = ", round(mean(fd$delta[in_fd]), 4),
    "；非 FerrDb 基因 = ", round(mean(fd$delta[!in_fd]), 4))
say("  Wilcoxon 秩和检验 P = ", signif(wilcox.test(fd$delta[in_fd], fd$delta[!in_fd])$p.value, 3))
say("  FerrDb 中显著上调 ", sum(fd$P_adj[in_fd] < 0.05 & fd$delta[in_fd] > 0),
    "、显著下调 ", sum(fd$P_adj[in_fd] < 0.05 & fd$delta[in_fd] < 0),
    "（BH P<0.05）")

# ============================================================
# 二、GSE273549（同一实验的 5 例子集 → 技术一致性，不是独立验证）
# ============================================================
b <- fread("data/raw/perturb/GSE273549_processed.txt.gz")
setnames(b, 1, "ensembl")
# GSE273549 只有 Ensembl ID，用 GSE243848 同一注释表映射回基因符号
map <- fread("data/raw/perturb/GSE243848_norm.txt.gz", select = c("ensembl", "gene_Ensembl"))
b <- merge(b, unique(map), by = "ensembl")
b <- b[!is.na(gene_Ensembl) & gene_Ensembl != "", ]
num_cols <- setdiff(names(b), c("ensembl", "gene_Ensembl"))
b <- b[order(rowMeans(as.matrix(b[, ..num_cols]), na.rm = TRUE), decreasing = TRUE), ]
b <- b[!duplicated(gene_Ensembl), ]
mat2 <- as.matrix(b[, ..num_cols]); rownames(mat2) <- b$gene_Ensembl
storage.mode(mat2) <- "double"
mat2 <- log2(mat2 + 1)
say("GSE273549：", nrow(mat2), " 基因 × ", ncol(mat2), " 样本")
lines2 <- c("G146","G34","G44","G62","G88")
mk2 <- function(trt, hyp) paste0(lines2, "_", trt, if (hyp) "_H" else "")
res_273 <- list(
  "RSL3_常氧" = paired_delta(mat2, mk2("treat", FALSE), mk2("ctr", FALSE)),
  "RSL3_低氧" = paired_delta(mat2, mk2("treat", TRUE),  mk2("ctr", TRUE)),
  "低氧_对照" = paired_delta(mat2, mk2("ctr", TRUE),    mk2("ctr", FALSE))
)
say("\n== GSE273549（5 例，技术重复）核心基因 ==")
for (nm in names(res_273)) {
  say("-- ", nm)
  print(res_273[[nm]][res_273[[nm]]$gene %in% core, ], digits = 3)
}
# 与 GSE243848 的逐基因 delta 相关（同 5 例）
for (nm in names(res_273)) {
  a <- res_243[[nm]]; a <- a[a$gene %in% res_273[[nm]]$gene, ]
  bb <- res_273[[nm]]; bb <- bb[match(a$gene, bb$gene), ]
  say("  两数据集 ", nm, " delta 的 Pearson r = ",
      round(cor(a$delta, bb$delta, use = "complete.obs"), 4))
}

# ============================================================
# 三、GSE274090（U251MG 放疗抵抗模型 + shIFI16）
# ============================================================
c1 <- fread("data/raw/perturb/GSE274090_counts.txt.gz")
c2 <- fread("data/raw/perturb/GSE274090_sh_counts.txt.gz")
mk3 <- function(dt) {
  m <- as.matrix(dt[, -1]); rownames(m) <- dt$gene_id
  storage.mode(m) <- "double"
  log2(m + 1)
}
m_un <- mk3(c1); m_sh <- mk3(c2)
two_group <- function(m, cols_a, cols_b) {
  a <- m[, cols_a, drop = FALSE]; b2 <- m[, cols_b, drop = FALSE]
  n1 <- ncol(a); n2 <- ncol(b2)
  mA <- rowMeans(a); mB <- rowMeans(b2)
  sA <- apply(a, 1, sd); sB <- apply(b2, 1, sd)
  se <- sqrt(sA^2 / n1 + sB^2 / n2)
  t <- ifelse(is.na(se) | se == 0, 0, (mB - mA) / se)
  df <- (sA^2 / n1 + sB^2 / n2)^2 / ((sA^2 / n1)^2 / (n1 - 1) + (sB^2 / n2)^2 / (n2 - 1))
  p <- 2 * pt(-abs(t), df)
  data.frame(gene = rownames(m), delta = mB - mA, t = t, P = p,
             P_adj = p.adjust(p, "BH"), row.names = NULL)
}
res_ur <- two_group(m_un, c("UN_1","UN_2","UN_3"), c("UR_1","UR_2","UR_3"))
res_sh <- two_group(m_sh, c("URN-1","URN-2","URN-3"), c("URS-1","URS-2_","URS-3"))
say("\n== GSE274090：放疗抵抗 vs 对照（3 vs 3）核心基因 ==")
print(res_ur[res_ur$gene %in% core, ], digits = 3)
say("== GSE274090：shIFI16 vs shNC（在放疗抵抗背景下，3 vs 3）核心基因 ==")
print(res_sh[res_sh$gene %in% core, ], digits = 3)
say("IFI16 与 HMOX1（原文轴）：")
print(rbind(res_ur[res_ur$gene %in% c("IFI16","HMOX1"), ],
            res_sh[res_sh$gene %in% c("IFI16","HMOX1"), ]), digits = 3)

# ============================================================
# 四、扰动响应一致性评分
# ============================================================
contrast_names <- c("RSL3_常氧","RSL3_低氧","低氧_对照","放疗抵抗_vs_对照","shIFI16_vs_shNC")
all_res <- list(res_243[["RSL3_常氧"]], res_243[["RSL3_低氧"]], res_243[["低氧_对照"]],
                res_ur, res_sh)
score_tab <- do.call(rbind, lapply(core, function(g) {
  row <- data.frame(gene = g, prior_sign = unname(prior[g]), row.names = NULL)
  for (i in seq_along(all_res)) {
    r <- all_res[[i]]; r <- r[r$gene == g, ]
    s <- if (nrow(r) == 0 || is.na(r$P) || is.na(prior[g])) 0 else if (r$P < 0.05) sign(r$delta) * prior[g] else 0
    row[[contrast_names[i]]] <- round(s, 2)
    row[[paste0("delta_", contrast_names[i])]] <- if (nrow(r)) round(r$delta, 3) else NA
  }
  row$score_sum <- sum(as.numeric(row[contrast_names]))
  row
}))
write.csv(score_tab, "results/tables/perturb_core_consistency.csv", row.names = FALSE)
say("\n== 扰动响应一致性评分（+1 同向显著，-1 反向显著，0 不显著）==")
print(score_tab[, c("gene","prior_sign", contrast_names, "score_sum")], digits = 3)

# 全部结果表
write.csv(do.call(rbind, lapply(names(res_243), function(nm) {
  x <- res_243[[nm]]; x$contrast <- nm; x
})), "results/tables/perturb_RSL3_contrasts.csv", row.names = FALSE)
write.csv(res_ur, "results/tables/perturb_radioresistant.csv", row.names = FALSE)
write.csv(res_sh, "results/tables/perturb_shIFI16.csv", row.names = FALSE)

# ============================================================
# 五、图
# ============================================================
# 1) 核心基因 × 对比 热图
M <- as.matrix(score_tab[, contrast_names]); rownames(M) <- core
colnames(M) <- c("RSL3_normoxia", "RSL3_hypoxia", "Hypoxia_ctrl", "Radioresistant_vs_ctrl", "shIFI16_vs_shNC")
star <- as.matrix(score_tab[, paste0("delta_", contrast_names)])
num <- matrix("", nrow(M), ncol(M), dimnames = dimnames(M))
for (i in 1:nrow(M)) for (j in 1:ncol(M)) {
  d <- score_tab[[paste0("delta_", contrast_names[j])]][i]
  pv <- all_res[[j]]$P[match(core[i], all_res[[j]]$gene)]
  num[i, j] <- paste0(sprintf("%.2f", d), if (!is.na(pv) && pv < 0.05) "*" else "")
}
png("results/figures/Perturb_core_heatmap.png", width = 1600, height = 1100, res = 150)
pheatmap(M, cluster_rows = FALSE, cluster_cols = FALSE, display_numbers = num,
         number_color = "black", fontsize_number = 10, fontsize_row = 11,
         color = colorRampPalette(c("#2E86C1", "white", "#C0392B"))(100),
         breaks = seq(-1, 1, length.out = 101), cellwidth = 90, cellheight = 40,
         legend = FALSE, main = "Core genes: log2FC under each perturbation (* P<0.05)",
         angle_col = 45)
dev.off()

# 2) RSL3 处理前后（按 GSC 株连线）
long <- do.call(rbind, lapply(names(res_243), function(nm) {
  if (nm == "低氧_对照") return(NULL)
  z <- cmp_243[[nm]]
  d <- mat[, z$num] - mat[, z$den]
  do.call(rbind, lapply(seq_along(lines), function(k) {
    data.frame(contrast = nm, line = lines[k], gene = core,
               delta = as.numeric(d[core, k]), stringsAsFactors = FALSE)
  }))
}))
long <- long[long$contrast != "低氧_对照", ]
long$gene <- factor(long$gene, levels = core)
long$contrast <- factor(long$contrast, levels = c("RSL3_常氧", "RSL3_低氧"))
p_rsl3 <- ggplot(long, aes(x = contrast, y = delta, colour = line)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(size = 1.8, position = position_jitter(width = 0.08, height = 0)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.35, colour = "black", linewidth = 0.4) +
  facet_wrap(~ gene, ncol = 4, scales = "free_y") +
  labs(x = NULL, y = "log2FC (RSL3 vs control, paired by GSC line)",
       title = "GSE243848: RSL3 response of core genes (n=8 GSC)") +
  theme_bw(base_size = 10) + theme(legend.position = "none")
ggsave("results/figures/Perturb_RSL3_core.png", p_rsl3, width = 10, height = 6, dpi = 300)

# 3) 经典标志 4 组箱线（确认扰动起效）
grp <- c(rep("Control", 8), rep("Hypoxia", 8), rep("RSL3", 8), rep("RSL3+Hypoxia", 8))
mk_long <- do.call(rbind, lapply(setdiff(markers, "IFI16"), function(g) {
  data.frame(gene = g, group = grp, value = as.numeric(mat[g, c(mk("ctr", FALSE), mk("ctr", TRUE), mk("treat", FALSE), mk("treat", TRUE))]))
}))
mk_long$group <- factor(mk_long$group, levels = c("Control","Hypoxia","RSL3","RSL3+Hypoxia"))
p_mk <- ggplot(mk_long, aes(x = group, y = value, fill = group)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3) +
  geom_jitter(width = 0.12, size = 0.8, alpha = 0.7) +
  facet_wrap(~ gene, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c(Control = "#7F8C8D", Hypoxia = "#2E86C1", RSL3 = "#C0392B", `RSL3+Hypoxia` = "#8E44AD")) +
  labs(x = NULL, y = "log2(normalized count + 1)", title = "GSE243848: canonical ferroptosis markers") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none")
ggsave("results/figures/Perturb_markers.png", p_mk, width = 10, height = 8, dpi = 300)

# 4) 放疗抵抗模型
p_ur <- ggplot(res_ur[res_ur$gene %in% c(core, "IFI16","HMOX1"), ],
               aes(x = delta, y = reorder(gene, delta), fill = delta > 0)) +
  geom_col() + geom_vline(xintercept = 0) +
  scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "#2E86C1"), guide = "none") +
  labs(x = "Radioresistant - Control (log2FC)", y = NULL, title = "GSE274090: radioresistant U251MG") +
  theme_bw(base_size = 10)
p_sh <- ggplot(res_sh[res_sh$gene %in% c(core, "IFI16","HMOX1"), ],
               aes(x = delta, y = reorder(gene, delta), fill = delta > 0)) +
  geom_col() + geom_vline(xintercept = 0) +
  scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "#2E86C1"), guide = "none") +
  labs(x = "shIFI16 - shNC (log2FC)", y = NULL, title = "GSE274090: shIFI16 in radioresistant cells") +
  theme_bw(base_size = 10)
ggsave("results/figures/Perturb_IFI16_axis.png", p_ur / p_sh, width = 8, height = 8, dpi = 300)

say("")
say("---- 验收 ----")
say("1) 先看 Perturb_markers.png：CHAC1 是否上调、GPX4/SLC7A11 是否变化——没变化说明扰动没起效，后面的结论不能用；")
say("2) 核心基因里同向显著越多（score_sum 越大），'跟着铁死亡走'的证据越强；")
say("3) GSE273549 与 GSE243848 是同一实验的 5 例子集（delta 相关接近 1），只能写'技术一致性'，不能写'独立验证'；")
say("4) GSE274090 每组只有 3 个重复，P 值只能作提示，重点看方向与效应量。")
