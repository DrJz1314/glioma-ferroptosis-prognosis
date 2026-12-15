# ============================================================
# 04b_volcano_replication.R
# 用途：把两个复核队列的差异结果也画出来（补充图 S1/S2），
#       并画一张「两队列 logFC 一致性」散点（补充图 S3），
#       回答「为什么主火山图只用 GSE4290、其他队列是不是也分析了」
# 说明：差异表已在 03/05/07 里算好，本脚本只读取并作图，不重算统计
# ============================================================

suppressPackageStartupMessages({ library(ggplot2); library(ggrepel) })
if (!dir.exists(".home")) dir.create(".home")
Sys.setenv(HOME = normalizePath(".home"))
say <- function(...) cat(paste0(...), "\n")

volcano <- function(df, title, fc_col = "logFC", p_col = "adj.P.Val",
                    up = "#C0392B", down = "#2E86C1", nlab = 8, out) {
  df$change <- "NS"
  df$change[df[[p_col]] < 0.05 & df[[fc_col]] >  1] <- "Up"
  df$change[df[[p_col]] < 0.05 & df[[fc_col]] < -1] <- "Down"
  df$change <- factor(df$change, levels = c("Up", "Down", "NS"))
  say(title, "：上调 ", sum(df$change == "Up"), "，下调 ", sum(df$change == "Down"))

  ok <- !is.na(df$symbol) & df$symbol != "" & !grepl("^ENSG", df$symbol)
  u <- df[df$change == "Up" & ok, ]; u <- u[order(u[[p_col]]), ]
  d <- df[df$change == "Down" & ok, ]; d <- d[order(d[[p_col]]), ]
  lab <- rbind(head(u, nlab), head(d, nlab))
  lab <- lab[!duplicated(lab$symbol), ]

  p <- ggplot(df, aes(.data[[fc_col]], -log10(.data[[p_col]]), colour = change)) +
    geom_point(size = 0.6, alpha = 0.7) +
    scale_colour_manual(values = c(Up = up, Down = down, NS = "grey78")) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    ggrepel::geom_text_repel(data = lab, aes(label = symbol), size = 2.6,
                             max.overlaps = 40, show.legend = FALSE) +
    labs(x = "log2 fold change (Tumor / Normal)", y = "-log10 (adjusted P)", title = title) +
    theme_bw(base_size = 11) + theme(legend.title = element_blank()) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))
  ggsave(out, p, width = 6.4, height = 5.4, dpi = 300)
}

# ---------- 1. GSE147352（RNA-seq，复核方向） ----------
d1 <- read.csv("results/tables/GSE147352_DEG.csv", stringsAsFactors = FALSE)
if ("symbol_name" %in% names(d1)) d1$symbol <- ifelse(!is.na(d1$symbol_name), d1$symbol_name, d1$symbol)
d1 <- d1[!is.na(d1$symbol) & d1$symbol != "", ]
volcano(d1, "GSE147352: 103 tumors vs 15 normal (RNA-seq)",
        out = "results/figures/DEG_volcano_GSE147352.png")

# ---------- 2. GSE50161（芯片，第三方复核） ----------
d2 <- read.csv("results/tables/GSE50161_DEG.csv", stringsAsFactors = FALSE)
d2 <- d2[!is.na(d2$symbol) & d2$symbol != "", ]
volcano(d2, "GSE50161: 34 GBM vs 13 normal",
        out = "results/figures/DEG_volcano_GSE50161.png")

# ---------- 3. 两队列 logFC 一致性散点 ----------
b <- read.csv("results/tables/robust_DEG_both.csv", stringsAsFactors = FALSE)
b <- b[!is.na(b$logFC_chip) & !is.na(b$logFC_rna), ]
r1 <- cor(b$logFC_chip, b$logFC_rna, method = "pearson")
say("GSE4290 vs GSE147352：n = ", nrow(b), "，logFC Pearson r = ", round(r1, 3))

p1 <- ggplot(b, aes(logFC_chip, logFC_rna)) +
  geom_point(size = 0.8, alpha = 0.5, colour = "#34495E") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#C0392B") +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  labs(x = "log2FC in GSE4290 (microarray)", y = "log2FC in GSE147352 (RNA-seq)",
       title = sprintf("Shared DEGs: n = %d, Pearson r = %.2f", nrow(b), r1)) +
  theme_bw(base_size = 11)
ggsave("results/figures/DEG_logFC_concordance.png", p1, width = 6.2, height = 5.4, dpi = 300)

r2 <- read.csv("results/tables/GSE50161_replication_check.csv", stringsAsFactors = FALSE)
r2 <- r2[!is.na(r2$logFC_chip) & !is.na(r2$logFC_50161), ]
r3 <- cor(r2$logFC_chip, r2$logFC_50161, method = "pearson")
say("GSE4290 vs GSE50161：n = ", nrow(r2), "，logFC Pearson r = ", round(r3, 3),
    "，方向一致率 ", round(100 * mean(r2$consistent, na.rm = TRUE), 1), "%")

p2 <- ggplot(r2, aes(logFC_chip, logFC_50161)) +
  geom_point(size = 0.8, alpha = 0.5, colour = "#34495E") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#C0392B") +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  labs(x = "log2FC in GSE4290", y = "log2FC in GSE50161",
       title = sprintf("Cross-check: n = %d, r = %.2f, concordant %.1f%%",
                       nrow(r2), r3, 100 * mean(r2$consistent, na.rm = TRUE))) +
  theme_bw(base_size = 11)
ggsave("results/figures/DEG_logFC_GSE50161.png", p2, width = 6.2, height = 5.4, dpi = 300)

say("")
say("输出：results/figures/DEG_volcano_GSE147352.png、DEG_volcano_GSE50161.png、")
say("      DEG_logFC_concordance.png、DEG_logFC_GSE50161.png")
