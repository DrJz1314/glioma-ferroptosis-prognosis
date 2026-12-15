suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
.libPaths(c("Rlibs", .libPaths()))
hub <- fread("results/tables/WGCNA_hub_genes.csv")
hub <- hub[hub == TRUE | hub == "TRUE"]
hub <- hub[!grepl("///", gene)]
setorder(hub, -kME)
top <- head(hub, 25)
top[, gene := factor(gene, levels = rev(gene))]
modcols <- c(brown = "#8B4513", blue = "#2E86C1", turquoise = "#40B5AD", grey = "#7F8C8D")
p <- ggplot(top, aes(x = kME, y = gene, colour = module)) +
  geom_segment(aes(x = 0.78, xend = kME, yend = gene, colour = module), linewidth = 0.6, alpha = 0.7) +
  geom_point(aes(size = GS_ferroptosis)) +
  scale_colour_manual(values = modcols, name = "Module") +
  scale_size_continuous(range = c(1.5, 5), name = "GS ferroptosis") +
  xlim(0.78, 1.0) +
  labs(x = "Module membership (kME)", y = NULL,
       title = "Top 25 hub genes") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 12),
        legend.position = "right")
ggsave("results/figures/WGCNA_hub_top.png", p, width = 6.5, height = 6.5, dpi = 300)
cat("saved WGCNA_hub_top.png; hub genes:", nrow(hub), "\n")
