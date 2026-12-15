# 46_cnv_panel_vector.R: CNV burden validation panel (vector PDF + PNG)
suppressPackageStartupMessages(library(ggplot2))
d <- read.csv("results/tables/scRNA_cnv_scores.csv", stringsAsFactors = FALSE)
# exclude neurons (n=16) from main display due to unstable small-sample CNV estimate
d2 <- d[d$cell_type != "Neuron", ]
d2$cell_type <- factor(d2$cell_type, levels = names(sort(tapply(d2$cnv_burden, d2$cell_type, median))))
auc <- function(y, x) { r <- rank(x); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
a <- auc(d2$marker_malignant, d2$cnv_burden)
lab <- data.frame(cell_type = levels(d2$cell_type),
                  n = as.integer(table(d2$cell_type)[levels(d2$cell_type)]))
p <- ggplot(d2, aes(cell_type, cnv_burden, fill = cell_type)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.85, linewidth = 0.3) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", linewidth = 0.35) +
  scale_fill_manual(values = c(Myeloid = "#2C7FB8", Oligodendrocyte = "#41AB5D",
                               Pericyte = "#6A51A3", Astrocyte = "#FDAE6B", Malignant = "#D95F0E")) +
  labs(x = NULL, y = "CNV burden (mean squared smoothed residual)",
       title = "CNV/aneuploidy validation of marker-defined cells (GSE84465)",
       subtitle = sprintf("Malignant vs non-malignant: AUC = %.3f (neurons n=16 excluded; all cells AUC = %.3f)", a, auc(d$marker_malignant, d$cnv_burden))) +
  annotate("text", x = seq_along(lab$cell_type), y = Inf, label = paste0("n=", lab$n), vjust = 1.3, size = 2.7) +
  coord_cartesian(clip = "off") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1),
        plot.title = element_text(hjust = 0.5, size = 11), plot.subtitle = element_text(hjust = 0.5, size = 8.5),
        plot.margin = margin(18, 8, 6, 8))
ggsave("results/figures_vector/scRNA_CNV_burden.pdf", p, width = 6.6, height = 4.2, units = "in", device = grDevices::pdf)
ggsave("results/figures/scRNA_CNV_burden.png", p, width = 6.6, height = 4.2, units = "in", dpi = 300)
write.csv(data.frame(comparison = c("malignant_vs_nonmalignant_all", "malignant_vs_nonmalignant_excl_neuron"),
                     AUC = c(auc(d$marker_malignant, d$cnv_burden), a)), "results/tables/scRNA_cnv_validation_summary.csv", row.names = FALSE)
cat("saved CNV panel\n")
