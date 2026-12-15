# 41_wgcna_relabel.R
# Replot only the WGCNA panels with colour + biological-programme labels.
.libPaths(c("Rlibs", .libPaths()))
suppressPackageStartupMessages({library(ggplot2); library(data.table)})
dir.create("results/figures_vector", showWarnings = FALSE, recursive = TRUE)

save_both <- function(p, name, w, h, dpi = 300) {
  ggsave(file.path("results/figures", paste0(name, ".png")), p, width = w, height = h, dpi = dpi)
  ggsave(file.path("results/figures_vector", paste0(name, ".pdf")), p, width = w, height = h,
         device = grDevices::pdf, useDingbats = FALSE)
  cat("saved", name, "\n")
}

w <- readRDS("results/wgcna/GSE4290_wgcna.rds")
mt <- w$mt; mtp <- w$mtp
mod_lab <- c(MEblue = "Blue (ECM/angiogenic)", MEbrown = "Brown (cell-cycle/mitosis)",
             MEturquoise = "Turquoise (neuronal/synaptic)", MEgrey = "Grey (unassigned)")
trait_lab <- c(grade_num = "WHO grade", is_GBM = "GBM status", ferroptosis = "Ferroptosis score")
mt_long <- as.data.frame(as.table(mt, stringsAsFactors = FALSE))
names(mt_long) <- c("module", "trait", "r")
pp <- as.data.frame(as.table(mtp, stringsAsFactors = FALSE)); names(pp) <- c("module", "trait", "p")
mt_long <- merge(mt_long, pp, by = c("module", "trait"))
mt_long$module <- factor(mod_lab[as.character(mt_long$module)],
                         levels = c("Grey (unassigned)", "Turquoise (neuronal/synaptic)",
                                    "Brown (cell-cycle/mitosis)", "Blue (ECM/angiogenic)"))
mt_long$trait <- factor(trait_lab[as.character(mt_long$trait)], levels = trait_lab)
mt_long$label <- paste0(signif(mt_long$r, 2), "\n(", signif(mt_long$p, 2), ")")
p_heat <- ggplot(mt_long, aes(trait, module, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = label), size = 3.3) +
  scale_fill_gradient2(low = "#2E86C1", mid = "white", high = "#C0392B", midpoint = 0,
                       limits = c(-1, 1), name = "correlation") +
  labs(x = NULL, y = NULL, title = "Module-trait relationships (GSE4290)") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save_both(p_heat, "WGCNA_module_trait", 7.6, 4.4)

hub <- fread("results/tables/WGCNA_hub_genes.csv")
modcols <- c("Blue (ECM/angiogenic)" = "#2E86C1", "Brown (cell-cycle/mitosis)" = "#8B4513",
             "Turquoise (neuronal/synaptic)" = "#40B5AD", "Grey (unassigned)" = "#7F8C8D")
hub[, module_lab := factor(module,
                           levels = c("blue","brown","turquoise","grey"),
                           labels = c("Blue (ECM/angiogenic)","Brown (cell-cycle/mitosis)",
                                      "Turquoise (neuronal/synaptic)","Grey (unassigned)"))]
mk_scatter <- function(y, ylab, title, file) {
  top <- hub[!grepl("///", gene)][order(-abs(get(y)))][1:5]
  p <- ggplot(hub, aes(x = kME, y = get(y), colour = module_lab)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey55") +
    geom_point(size = 1.8, alpha = 0.75) +
    ggrepel::geom_text_repel(data = top, aes(label = gene), size = 2.6, colour = "grey15",
                             show.legend = FALSE, max.overlaps = 20, min.segment.length = 0) +
    scale_colour_manual(values = modcols, name = "WGCNA module") +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.16))) +
    labs(x = "Module membership (kME)", y = ylab, title = title) +
    theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
  save_both(p, file, 8.4, 6.2)
}
mk_scatter("GS_ferroptosis", "Gene significance for ferroptosis score",
           "Hub genes: kME vs ferroptosis significance", "Supp_WGCNA_kME_GS_ferroptosis")
mk_scatter("GS_grade", "Gene significance for WHO grade",
           "Hub genes: kME vs grade significance", "Supp_WGCNA_kME_GS_grade")

hc <- hub[, .(hub_genes = .N), by = module_lab]
hc[, module_lab := factor(module_lab,
      levels = c("Blue (ECM/angiogenic)","Brown (cell-cycle/mitosis)","Turquoise (neuronal/synaptic)"),
      labels = c("Blue\n(ECM/angiogenic)","Brown\n(cell-cycle/mitosis)","Turquoise\n(neuronal/synaptic)"))]
p <- ggplot(hc, aes(x = module_lab, y = hub_genes, fill = module_lab)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(aes(label = hub_genes), vjust = -0.3, size = 3.5) +
  scale_fill_manual(values = c("Blue\n(ECM/angiogenic)" = "#2E86C1",
                               "Brown\n(cell-cycle/mitosis)" = "#8B4513",
                               "Turquoise\n(neuronal/synaptic)" = "#40B5AD")) +
  labs(x = "WGCNA module", y = "Number of hub genes", title = "Hub genes by WGCNA module") +
  theme_bw(base_size = 11)
save_both(p, "Supp_WGCNA_hub_counts", 7.0, 5.2)
