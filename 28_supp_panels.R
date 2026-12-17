# 28_supp_panels.R — supplementary vector panels needed for grouped S1–S8
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(grid) })
OUT <- "results/figures_vector"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---------- S2: WGCNA diagnostics ----------
hub <- fread("results/tables/WGCNA_hub_genes.csv")
mod_lab <- c(blue = "Blue (ECM/angiogenic)", brown = "Brown (cell-cycle/mitosis)",
             turquoise = "Turquoise (neuronal/synaptic)", grey = "Grey (unassigned)")
hub[, module_lab := factor(mod_lab[module], levels = unname(mod_lab))]
modcols <- c("Blue (ECM/angiogenic)" = "#2E86C1", "Brown (cell-cycle/mitosis)" = "#8B4513",
             "Turquoise (neuronal/synaptic)" = "#40B5AD", "Grey (unassigned)" = "#7F8C8D")
mk_scatter <- function(y, ylab, title, file, lab_n = 5) {
  top <- hub[!grepl("///", gene)][order(-abs(get(y)))][1:lab_n]
  p <- ggplot(hub, aes(x = kME, y = get(y), colour = module_lab)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey55") +
    geom_point(size = 1.8, alpha = .75) +
    geom_text(data = top, aes(label = gene), size = 2.6, vjust = -0.9, colour = "grey15", show.legend = FALSE) +
    scale_colour_manual(values = modcols, name = "WGCNA module") +
    labs(x = "Module membership (kME)", y = ylab, title = title) +
    theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
  pdf(file.path(OUT, file), width = 8, height = 6.2, useDingbats = FALSE)
  print(p); dev.off()
}
mk_scatter("GS_ferroptosis", "Gene significance for ferroptosis score",
           "Hub genes: kME vs ferroptosis significance", "Supp_WGCNA_kME_GS_ferroptosis.pdf")
mk_scatter("GS_grade", "Gene significance for WHO grade",
           "Hub genes: kME vs grade significance", "Supp_WGCNA_kME_GS_grade.pdf")

hc <- hub[, .(hub_genes = .N), by = module_lab]
hc[, module_lab := factor(module_lab, levels = c("Blue (ECM/angiogenic)", "Brown (cell-cycle/mitosis)",
      "Turquoise (neuronal/synaptic)"), labels = c("Blue\n(ECM/angiogenic)", "Brown\n(cell-cycle/mitosis)", "Turquoise\n(neuronal/synaptic)"))]
p <- ggplot(hc, aes(x = module_lab, y = hub_genes, fill = module_lab)) +
  geom_col(width = .65, show.legend = FALSE) +
  geom_text(aes(label = hub_genes), vjust = -0.3, size = 3.5) +
  scale_fill_manual(values = c("Blue\n(ECM/angiogenic)" = "#2E86C1", "Brown\n(cell-cycle/mitosis)" = "#8B4513", "Turquoise\n(neuronal/synaptic)" = "#40B5AD")) +
  labs(x = "Module", y = "Number of hub genes", title = "Hub genes by WGCNA module") +
  theme_bw(base_size = 11)
pdf(file.path(OUT, "Supp_WGCNA_hub_counts.pdf"), width = 6.2, height = 5, useDingbats = FALSE)
print(p); dev.off()

# ---------- S3: ML diagnostics ----------
univ <- fread("results/tables/ml_univariate_cox.csv")
univ[, gene := factor(gene, levels = rev(gene[order(HR)]))]
p <- ggplot(univ, aes(x = HR, y = gene)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = .25, colour = "grey45") +
  geom_point(size = 1.8, colour = "#C0392B") +
  scale_x_log10() +
  labs(x = "Hazard ratio (log scale)", y = NULL, title = "Univariate Cox regression of candidate genes") +
  theme_bw(base_size = 10) + theme(axis.text.y = element_text(size = 7), panel.grid.minor = element_blank())
pdf(file.path(OUT, "Supp_ML_univariate_forest.pdf"), width = 7.5, height = 11, useDingbats = FALSE)
print(p); dev.off()

votes <- fread("results/tables/ml_votes.csv")
core <- fread("results/tables/core_genes.csv")
cnt <- data.frame(
  stage = c("Univariate Cox", "LASSO", "Random forest", "XGBoost", "≥3 algorithms", "All 4 algorithms", "Final core genes"),
  n = c(sum(votes$univariate == 1), sum(votes$lasso == 1), sum(votes$rsf == 1), sum(votes$xgb == 1),
        sum(votes$n_methods >= 3), sum(votes$n_methods == 4), nrow(core))
)
cnt$stage <- factor(cnt$stage, levels = rev(cnt$stage))
p <- ggplot(cnt, aes(x = stage, y = n)) +
  geom_col(fill = "#2E86C1", width = .65) +
  geom_text(aes(label = n), hjust = -0.25, size = 3.5) +
  coord_flip() + ylim(0, max(cnt$n) * 1.12) +
  labs(x = NULL, y = "Number of genes retained", title = "Genes retained at each selection stage") +
  theme_bw(base_size = 11)
pdf(file.path(OUT, "Supp_ML_algorithm_counts.pdf"), width = 7.2, height = 4.8, useDingbats = FALSE)
print(p); dev.off()

mv <- merge(univ[, .(gene, HR)], votes[, .(gene, bootstrap, n_methods)], by = "gene")
sel <- mv[gene %in% core$gene]
p <- ggplot(mv, aes(x = HR, y = bootstrap, colour = factor(n_methods))) +
  geom_hline(yintercept = 0.6, linetype = 2, colour = "grey45") +
  geom_point(size = 2.2, alpha = .85) +
  geom_text(data = sel, aes(label = gene), size = 2.7, vjust = -0.8, colour = "grey10", show.legend = FALSE) +
  scale_x_log10() + scale_colour_manual(values = c("1" = "grey65", "2" = "#7FB3D5", "3" = "#2E86C1", "4" = "#C0392B"), name = "Algorithms selecting") +
  labs(x = "Univariate Cox HR (log scale)", y = "Selection frequency (subsampling)",
       title = "Stability vs effect size for candidate genes") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
pdf(file.path(OUT, "Supp_ML_HR_vs_bootstrap.pdf"), width = 7.2, height = 5.4, useDingbats = FALSE)
print(p); dev.off()

# ---------- S6: immune supplemental panels ----------
mcp_cg <- fread("results/tables/immune_mcpcounter_cgga693_with_risk.csv")
cols <- setdiff(names(mcp_cg), c("sample", "risk", "group"))
long <- melt(mcp_cg, id.vars = "group", measure.vars = cols, variable.name = "cell_type", value.name = "score")
p <- ggplot(long, aes(x = group, y = score, fill = group)) +
  geom_boxplot(outlier.size = .4, width = .65) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
  labs(x = NULL, y = "Score", title = "MCP-counter scores by risk group (CGGA693)") +
  theme_bw(base_size = 10) + theme(legend.position = "top")
pdf(file.path(OUT, "Supp_MCP_CGGA693_boxes.pdf"), width = 12, height = 5, useDingbats = FALSE)
print(p); dev.off()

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
pdf(file.path(OUT, "Supp_immune_method_concordance.pdf"), width = 7.2, height = 4.5, useDingbats = FALSE)
print(p); dev.off()

# ---------- panel labels A–K ----------
for (L in LETTERS[1:11]) {
  pdf(file.path(OUT, "labels", sprintf("label_%s.pdf", L)), width = 0.55, height = 0.55, useDingbats = FALSE)
  grid.newpage()
  grid.text(L, x = unit(0.5, "npc"), y = unit(0.5, "npc"), gp = gpar(fontsize = 22, fontface = "bold"))
  dev.off()
}
cat("supplementary panels done\n")
