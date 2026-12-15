titles <- c(
  S1 = "Figure S1. Quality control and cross-platform replication of discovery datasets",
  S2 = "Figure S2. WGCNA module diagnostics: module membership, gene significance and module composition",
  S3 = "Figure S3. Candidate prioritisation and machine-learning selection diagnostics",
  S4 = "Figure S4. Prognostic model diagnostics, incremental value and pathway associations",
  S5 = "Figure S5. Extended external validation, clinical subgroup performance and molecular-subtype analyses",
  S6 = "Figure S6. Immune-score associations and cross-method deconvolution concordance",
  S7 = "Figure S7. Single-cell ferroptosis landscape in GSE84465 and GSE131928",
  S8 = "Figure S8. Cell-cell communication landscape in GSE84465 (CellChat)",
  S9 = "Figure S9. Drug-target enrichment and cell-line perturbation response details"
)
dir.create("results/figures_vector/titles", showWarnings = FALSE, recursive = TRUE)
for (nm in names(titles)) {
  pdf(file.path("results/figures_vector/titles", paste0(nm, "_title.pdf")),
      width = 13.33, height = 0.55, useDingbats = FALSE)
  par(mar = c(0,0,0,0))
  plot.new(); plot.window(xlim = c(0,1), ylim = c(0,1))
  text(0.005, 0.5, titles[[nm]], adj = c(0,0.5), cex = 1.35, font = 2)
  dev.off()
}
cat("titles done\n")
