suppressPackageStartupMessages({library(data.table); library(ggplot2)})
cc <- fread("results/tables/immune_method_concordance.csv")
cc[, dir_ss := ifelse(beta_ssgsea > 0, "Higher in High", "Lower in High")]
cc[, dir_mcp := ifelse(delta > 0, "Higher in High", "Lower in High")]
cc[, concord := dir_ss == dir_mcp]
cc <- unique(cc[, .(ssgsea_type, dir_ss, dir_mcp, concord)])
ld <- rbind(data.frame(cell = cc$ssgsea_type, method = "ssGSEA", dir = cc$dir_ss),
            data.frame(cell = cc$ssgsea_type, method = "MCP-counter", dir = cc$dir_mcp))
p <- ggplot(ld, aes(x = method, y = cell, fill = dir)) +
  geom_tile(colour = "white", linewidth = .8) +
  scale_fill_manual(values = c("Higher in High" = "#C0392B", "Lower in High" = "#2E86C1")) +
  labs(x = NULL, y = NULL, fill = "Direction",
       title = "Directional agreement between ssGSEA and MCP-counter",
       subtitle = sprintf("%d of %d matched populations concordant", sum(cc$concord), nrow(cc))) +
  theme_bw(base_size = 11) + theme(panel.grid = element_blank())
pdf("results/figures/Supp_immune_method_concordance.pdf", width = 7.2, height = 4.5, useDingbats = FALSE)
print(p); dev.off()
png("results/figures/Supp_immune_method_concordance.png", width = 1600, height = 1000, res = 200)
print(p); dev.off()
cat("concordant", sum(cc$concord), "of", nrow(cc), "\n")
