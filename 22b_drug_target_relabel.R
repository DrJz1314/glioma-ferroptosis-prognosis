# 22b_drug_target_relabel.R
# 目的：DGIdb 返回药名别名（如 GEMCITABINE HYDROCHLORIDE），按前缀映射回 drug_risk_diff.csv 的输入药名，
#       合并同一药的不同盐/前药靶点，重新计算靶点表达方向与背景正确的 Fisher 检验。
suppressPackageStartupMessages({library(ggplot2)})
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

dd <- read.csv("results/tables/drug_risk_diff.csv", check.names = FALSE)
dd$clean <- toupper(sub("_[0-9]+$", "", dd$drug))
dd$direction <- ifelse(dd$delta < 0, "More sensitive in high-risk", "More resistant in high-risk")

dt <- read.csv("results/tables/dgidb_predicted_drug_targets.csv", check.names = FALSE)
al <- unique(dt$dgidb_drug)
map_parent <- function(alias) {
  hit <- dd$clean[startsWith(alias, dd$clean)]
  if (length(hit) == 0) return(NA_character_)
  hit[which.max(nchar(hit))]
}
amap <- data.frame(dgidb_drug = al, stringsAsFactors = FALSE)
amap$input_clean <- vapply(amap$dgidb_drug, map_parent, character(1))
amap$match_type <- ifelse(is.na(amap$input_clean), "unmapped",
                          ifelse(amap$dgidb_drug == amap$input_clean, "exact", "alias"))
write.csv(amap, "results/tables/dgidb_drug_alias_map.csv", row.names = FALSE)
cat("别名映射：", sum(amap$match_type == "exact"), " exact, ", sum(amap$match_type == "alias"),
    " alias, ", sum(amap$match_type == "unmapped"), " unmapped\n", sep = "")

dt$input_clean <- amap$input_clean[match(dt$dgidb_drug, amap$dgidb_drug)]
dt <- dt[!is.na(dt$input_clean), ]
# 同一输入药、同一靶点只保留最高互作分
dt <- dt[order(dt$input_clean, dt$target_gene, -dt$interactionScore), ]
dt <- dt[!duplicated(dt[, c("input_clean", "target_gene")]), ]

tt <- read.csv("results/tables/TCGA_risk_DEG.csv", check.names = FALSE)
tt$logFC <- as.numeric(tt$logFC); tt$adj.P.Val <- as.numeric(tt$adj.P.Val)
n_all_up <- sum(tt$logFC > 0); n_all_dn <- sum(tt$logFC <= 0)
dt$logFC_high_vs_low <- tt$logFC[match(dt$target_gene, tt$gene)]
dt$adjP <- tt$adj.P.Val[match(dt$target_gene, tt$gene)]
dt$in_deg <- dt$target_gene %in% tt$gene
dt <- merge(dt, unique(dd[, c("clean", "drug", "delta", "P_adj", "direction")]),
            by.x = "input_clean", by.y = "clean", all.x = TRUE)
write.csv(dt, "results/tables/drug_target_risk_alignment_targets_merged.csv", row.names = FALSE)

rows <- lapply(split(dt, dt$input_clean), function(x) {
  x <- x[!is.na(x$logFC_high_vs_low), ]
  if (nrow(x) == 0) return(NULL)
  n_up <- sum(x$logFC_high_vs_low > 0); n_dn <- sum(x$logFC_high_vs_low <= 0)
  fp <- fisher.test(matrix(c(n_up, n_dn, n_all_up - n_up, n_all_dn - n_dn), nrow = 2))$p.value
  data.frame(input_clean = x$input_clean[1], drug = x$drug[1], delta = x$delta[1],
             direction = x$direction[1], n_targets = nrow(x), n_up = n_up,
             frac_up = n_up / nrow(x), n_fdr_sig = sum(x$adjP < 0.05, na.rm = TRUE),
             median_logFC = median(x$logFC_high_vs_low),
             mean_logFC = mean(x$logFC_high_vs_low),
             fisher_p = fp,
             dgidb_aliases = paste(unique(x$dgidb_drug), collapse = "; "),
             stringsAsFactors = FALSE)
})
merged <- do.call(rbind, rows)
merged$fisher_p_adj <- p.adjust(merged$fisher_p, method = "BH")
merged <- merged[order(-merged$frac_up, merged$fisher_p), ]
write.csv(merged, "results/tables/drug_target_risk_alignment_merged.csv", row.names = FALSE)

cat("\n合并后对齐（按靶点高风险上调比例排序）：\n")
print(merged[, c("drug", "delta", "n_targets", "n_up", "frac_up", "median_logFC", "fisher_p", "fisher_p_adj")])

merged$lab <- paste0(merged$input_clean, " (n=", merged$n_targets, ")")
p <- ggplot(merged, aes(x = median_logFC, y = reorder(lab, median_logFC), fill = direction)) +
  geom_col() + geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
  labs(x = "Median log2FC of drug targets (High vs Low risk)", y = NULL, fill = NULL,
       title = "Predicted drug targets: expression direction in high-risk TCGA gliomas") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave("results/figures/Drug_target_risk_alignment.png", p, width = 8.5, height = 7, dpi = 300)

cat("\n输出：results/tables/dgidb_drug_alias_map.csv、drug_target_risk_alignment_merged.csv、",
    "drug_target_risk_alignment_targets_merged.csv；图 results/figures/Drug_target_risk_alignment.png\n", sep = "")
