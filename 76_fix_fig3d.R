suppressPackageStartupMessages(library(ggplot2))
d <- read.csv("results/tables/ml_bootstrap_freq.csv", check.names = FALSE)
d <- head(d[order(d$freq, decreasing = TRUE), ], 25)
p <- ggplot(d, aes(x = reorder(gene, freq), y = freq)) +
  geom_col(fill = ifelse(d$freq >= 0.6, "#27AE60", "grey70")) +
  geom_hline(yintercept = 0.6, linetype = "dashed") +
  coord_flip() +
  labs(x = NULL, y = "Selection frequency", title = "LASSO stability (100 subsampling iterations)") +
  theme_bw(base_size = 11)
pdf("results/figures_vector/ML_bootstrap.pdf", width=10, height=7.33)
print(p); dev.off()
png("results/figures/ML_bootstrap.png", width = 1500, height = 1100, res = 150)
print(p); dev.off()
cat("saved ML_bootstrap\n")
