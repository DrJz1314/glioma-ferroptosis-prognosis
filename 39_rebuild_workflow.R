# Rebuild compact vector workflow panel (Fig. 1A) with a wider aspect ratio
suppressPackageStartupMessages({ library(grid) })
dir.create("results/figures_vector", showWarnings = FALSE, recursive = TRUE)
pdf("results/figures_vector/Fig01A_workflow.pdf", width = 16, height = 8.0, useDingbats = FALSE)
grid.newpage()
boxcol <- "#223A5E"; fillcol <- "#F3F7FC"
draw_box <- function(x, y, w, h, title, body = NULL, tsize = 12, bsize = 9.5) {
  grid.roundrect(x = unit(x, "npc"), y = unit(y, "npc"), width = unit(w, "npc"),
                 height = unit(h, "npc"), r = unit(0.010, "npc"),
                 gp = gpar(col = boxcol, fill = fillcol, lwd = 1.4))
  grid.text(title, x = unit(x, "npc"), y = unit(y + h / 2 - 0.032, "npc"),
            gp = gpar(col = boxcol, fontsize = tsize, fontface = "bold"))
  if (!is.null(body)) {
    grid.text(body, x = unit(x, "npc"), y = unit(y - 0.012, "npc"),
              gp = gpar(col = "grey15", fontsize = bsize, lineheight = 1.15))
  }
}
arrow_down <- function(x, y0, y1) {
  grid.segments(x0 = unit(x, "npc"), y0 = unit(y0, "npc"), x1 = unit(x, "npc"), y1 = unit(y1, "npc"),
                gp = gpar(col = boxcol, lwd = 1.5),
                arrow = arrow(length = unit(0.07, "inches"), type = "closed"))
}
grid.text("Study workflow", x = unit(0.5, "npc"), y = unit(0.965, "npc"),
          gp = gpar(fontsize = 18, fontface = "bold", col = boxcol))
draw_box(0.5, 0.825, 0.93, 0.135, "1. Data acquisition and preprocessing",
         "TCGA-LGG/GBM (n = 658)  |  CGGA mRNAseq_325 / mRNAseq_693 (n = 222 / 404)  |  GEO: GSE4290, GSE147352, GSE50161, GSE13041, GSE83300, GSE16011\nFerrDb v2 (564 genes)  |  two single-cell datasets  |  perturbation / resistance datasets  |  DepMap 24Q4 and CPTAC GBM")
arrow_down(0.5, 0.7575, 0.7325)
draw_box(0.5, 0.655, 0.93, 0.135, "2. Differential expression and cross-platform consensus",
         "GSE4290: 2,649 DEGs (1,056 up / 1,593 down)  →  1,933 direction-consistent DEGs across GSE4290 + GSE147352  →  1,626 high-confidence DEGs\nGO / KEGG enrichment of GSE4290 DEGs; cross-platform log2FC concordance (Pearson r = 0.93 across 1,937 shared genes)")
arrow_down(0.5, 0.5875, 0.5625)
draw_box(0.5, 0.475, 0.93, 0.155, "3. Co-expression network and candidate prioritisation",
         "WGCNA in 153 GSE4290 tumours: 4 modules, 221 hub genes (|kME| >= 0.8, |GS| >= 0.5); Blue module-ferroptosis score r = 0.79\nHigh-confidence DEGs + WGCNA hubs + FerrDb = 41 candidates  ->  LASSO-Cox / RSF / XGBoost + subsampling stability  ->  7 genes, 6-gene Cox model")
arrow_down(0.5, 0.3975, 0.3725)
draw_box(0.5, 0.285, 0.93, 0.155, "4. Prognostic model, validation and clinical/molecular independence",
         "Training (TCGA, n = 658): C-index 0.857 (bootstrap optimism-corrected 0.854); AUC 0.899 / 0.936 / 0.873 (12 / 36 / 60 months); nested CV 0.848 / 0.850\nFive external cohorts: CGGA325 (0.753), CGGA693 (0.717), GSE16011 (0.709), GSE83300 (0.628), GSE13041 (0.548); calibration / DCA; molecular adjustment")
arrow_down(0.5, 0.2075, 0.1825)
draw_box(0.5, 0.095, 0.93, 0.155, "5. Single-cell, perturbation and translational characterisation",
         "GSE84465 (4 GBM, 3,542 cells) and GSE131928 (28 GBM, 7,930 cells): cell-of-origin and malignant-cell ferroptosis association\nRSL3 / erastin perturbation (GSE243848, GSE273549, GSE236253), radiotherapy resistance (GSE274090); DepMap dependency; CPTAC proteomics; immune deconvolution; CellChat")
dev.off()
cat("saved results/figures_vector/Fig01A_workflow.pdf\n")
