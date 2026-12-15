# 40_replot_panels.R
# Replot selected panels with readable WGCNA module names and unified P-value annotations.
# Outputs both PNG (results/figures) and vector PDF (results/figures_vector), keeping natural sizes.

.libPaths(c("Rlibs", .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(dplyr); library(tidyr)
  library(patchwork); library(Seurat)
})
dir.create("results/figures_vector", showWarnings = FALSE, recursive = TRUE)

star <- function(p) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns"))))
}
save_both <- function(p, name, w, h, dpi = 300) {
  ggsave(file.path("results/figures", paste0(name, ".png")), p, width = w, height = h, dpi = dpi)
  ggsave(file.path("results/figures_vector", paste0(name, ".pdf")), p, width = w, height = h,
         device = grDevices::pdf, useDingbats = FALSE)
  cat("saved", name, "\n")
}

# ---------- shared TCGA risk groups ----------
expr <- readRDS("data/processed/TCGA_expr.rds")
cli <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
m <- readRDS("results/model/cox_model.rds")
cli$OS_mon <- cli$OS / 30.44
cli$risk <- 0
for (k in seq_along(m$genes)) {
  g <- m$genes[k]
  cli$risk <- cli$risk + (as.numeric(expr[g, cli$sample]) - m$mu[g]) / m$sds[g] * m$beta[k]
}
cli$group <- factor(ifelse(cli$risk > m$cut_off, "High", "Low"), levels = c("Low", "High"))

# ============================================================
# 1. WGCNA module-trait heatmap (main Fig 2A) and S2 diagnostics
# ============================================================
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
  save_both(p, file, 8, 6.2)
}
mk_scatter("GS_ferroptosis", "Gene significance for ferroptosis score",
           "Hub genes: kME vs ferroptosis significance", "Supp_WGCNA_kME_GS_ferroptosis")
mk_scatter("GS_grade", "Gene significance for WHO grade",
           "Hub genes: kME vs grade significance", "Supp_WGCNA_kME_GS_grade")

hc <- hub[, .(hub_genes = .N), by = module_lab]
# wrap the long x labels for the hub-count panel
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
save_both(p, "Supp_WGCNA_hub_counts", 6.2, 5)

# ============================================================
# 2. Immune ssGSEA boxplots (main Fig 6B), MCP/xCell and S6B boxes
# ============================================================
score <- read.csv("results/tables/immune_scores.csv", row.names = 1, check.names = FALSE)
diff <- read.csv("results/tables/immune_diff.csv", stringsAsFactors = FALSE)
adj <- read.csv("results/tables/immune_diff_adjusted.csv", stringsAsFactors = FALSE)
cl <- cli[match(rownames(score), cli$sample), ]
long <- data.frame(sample = rep(rownames(score), times = ncol(score)),
                   cell_type = rep(colnames(score), each = nrow(score)),
                   value = as.numeric(as.matrix(score)))
long$group <- cl$group[match(long$sample, cl$sample)]
long$cell_type <- factor(long$cell_type, levels = colnames(score)[order(diff$delta)])
pmap <- setNames(adj$P_adj, adj$cell_type)
ann <- long %>% group_by(cell_type) %>% summarise(mx = max(value), mn = min(value), .groups = "drop")
ann$lab <- star(pmap[as.character(ann$cell_type)])
ann$x <- ann$mx + 0.04 * (ann$mx - ann$mn)
p_box <- ggplot(long, aes(x = value, y = cell_type, fill = group)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3, width = 0.65) +
  geom_text(data = ann, aes(x = x, y = cell_type, label = lab), inherit.aes = FALSE,
            size = 3.2, hjust = 0) +
  scale_fill_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.09))) +
  labs(x = "ssGSEA score", y = NULL, title = "Immune cell infiltration by risk group") +
  theme_bw(base_size = 10) + theme(legend.position = "top", legend.title = element_blank())
save_both(p_box, "Immune_boxes", 10, 8.667)

plot_grouped_boxes <- function(dat, cols, pvals, title, name, w, h, ncol = 5) {
  cols <- intersect(cols, names(dat))
  pd <- pivot_longer(dat[, c("group", cols)], cols = all_of(cols),
                     names_to = "cell_type", values_to = "score")
  pd$cell_type <- factor(pd$cell_type, levels = cols)
  an <- pd %>% group_by(cell_type) %>%
    summarise(mx = max(score, na.rm = TRUE), mn = min(score, na.rm = TRUE), .groups = "drop")
  an$lab <- star(pvals[as.character(an$cell_type)])
  an$y <- an$mx + 0.10 * (an$mx - an$mn)
  p <- ggplot(pd, aes(x = group, y = score, fill = group)) +
    geom_boxplot(outlier.size = 0.4, width = 0.65) +
    geom_text(data = an, aes(x = 1.5, y = y, label = lab), inherit.aes = FALSE,
              size = 3.0, vjust = 0) +
    facet_wrap(~ cell_type, scales = "free_y", ncol = ncol) +
    scale_fill_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(title = title, x = NULL, y = "Score") +
    theme_bw(base_size = 10) + theme(legend.position = "top")
  save_both(p, name, w, h)
}

# MCP-counter TCGA
mcp_tcga <- read.csv("results/tables/immune_mcpcounter_tcga.csv", row.names = 1, check.names = FALSE)
d_mcp <- cbind(cl[match(rownames(mcp_tcga), cl$sample), c("sample", "risk", "group")], mcp_tcga)
mdiff <- read.csv("results/tables/immune_mcpcounter_diff.csv", stringsAsFactors = FALSE)
md <- subset(mdiff, cohort == "TCGA")
pmap <- setNames(md$P_wilcox_BH, md$cell_type)
plot_grouped_boxes(d_mcp, colnames(mcp_tcga), pmap, "MCP-counter scores by risk group (TCGA)",
                   "Immune_mcpcounter_boxes", 12, 4.5, 5)

# xCell TCGA
xc <- read.csv("results/tables/immune_xcell_tcga.csv", row.names = 1, check.names = FALSE)
xc_show <- c("ImmuneScore", "StromaScore", "MicroenvironmentScore", "CD8+ T-cells", "CD4+ T-cells",
             "B-cells", "NK cells", "Monocytes", "Macrophages", "Macrophages M2", "Dendritic cells",
             "Endothelial cells", "Fibroblasts", "Tregs")
xc_show <- intersect(xc_show, colnames(xc))
d_xc <- cbind(cl[match(rownames(xc), cl$sample), c("sample", "risk", "group")], xc)
xd <- read.csv("results/tables/immune_xcell_diff.csv", stringsAsFactors = FALSE)
pmap <- setNames(xd$P_wilcox_BH, xd$cell_type)
plot_grouped_boxes(d_xc, xc_show, pmap, "xCell scores by risk group (TCGA)",
                   "Immune_xcell_boxes", 12, 4.5, 5)

# MCP-counter CGGA693 (supplementary S6B)
cg <- fread("results/tables/immune_mcpcounter_cgga693_with_risk.csv")
cg <- as.data.frame(cg)
cg$group <- factor(cg$group, levels = c("Low", "High"))
cg_cols <- setdiff(names(cg), c("sample", "risk", "group"))
pvals <- sapply(cg_cols, function(ct) {
  suppressWarnings(wilcox.test(cg[[ct]][cg$group == "High"], cg[[ct]][cg$group == "Low"])$p.value)
})
pvals <- p.adjust(pvals, "BH")
plot_grouped_boxes(cg, cg_cols, pvals, "MCP-counter scores by risk group (CGGA693)",
                   "Supp_MCP_CGGA693_boxes", 12, 5, 5)

# ============================================================
# 3. Drug sensitivity boxplots (main Fig 8B/C)
# ============================================================
ic <- read.csv("results/tables/drug_IC50_predicted.csv", row.names = 1, check.names = FALSE)
res <- read.csv("results/tables/drug_risk_diff.csv", stringsAsFactors = FALSE)
grp <- cli$group[match(rownames(ic), cli$sample)]
top <- rbind(head(res[res$delta < 0, ], 10), head(res[res$delta > 0, ], 10))
top$label <- sub("_[0-9]+$", "", top$drug)
top$dir <- ifelse(top$delta < 0, "High risk more sensitive", "High risk less sensitive")
long_d <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) {
  data.frame(drug = top$drug[i], label = top$label[i], dir = top$dir[i],
             group = grp, ic50 = as.numeric(ic[, top$drug[i]]), stringsAsFactors = FALSE)
}))
long_d$label <- factor(long_d$label, levels = unique(long_d$label[order(long_d$dir, long_d$ic50)]))
ds <- read.csv("results/tables/drug_risk_diff.csv", stringsAsFactors = FALSE)
# P values per stripped drug label (use same drug rows)
top$P_adj <- ds$P_adj[match(top$drug, ds$drug)]
pmap <- setNames(top$P_adj, top$label)
mk_drug <- function(dir) {
  dd <- long_d[long_d$dir == dir, ]
  an <- dd %>% group_by(label) %>% summarise(mx = max(ic50), mn = min(ic50), .groups = "drop")
  an$lab <- star(pmap[as.character(an$label)])
  an$y <- an$mx + 0.10 * (an$mx - an$mn)
  ggplot(dd, aes(x = group, y = ic50, fill = group)) +
    geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
    geom_text(data = an, aes(x = 1.5, y = y, label = lab), inherit.aes = FALSE,
              size = 3.0, vjust = 0) +
    facet_wrap(~ label, scales = "free_y", ncol = 5) +
    scale_fill_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
    labs(x = NULL, y = "Predicted IC50 (ln)",
         title = if (dir == "High risk more sensitive") "Drugs more sensitive in high-risk group" else "Drugs less sensitive in high-risk group") +
    theme_bw(base_size = 9) + theme(legend.position = "none")
}
save_both(mk_drug("High risk more sensitive"), "Drug_high_sensitive", 10.5, 5.6)
save_both(mk_drug("High risk less sensitive"), "Drug_high_resistant", 10.5, 5.6)

# ============================================================
# 4. Perturbation marker boxplots (main Fig 8E): paired t-test stars
# ============================================================
raw <- fread("data/raw/perturb/GSE243848_norm.txt.gz")
raw <- raw[!is.na(gene_Ensembl) & gene_Ensembl != "", ]
ord <- order(rowMeans(as.matrix(raw[, 4:35]), na.rm = TRUE), decreasing = TRUE)
raw <- raw[ord, ]
raw <- raw[!duplicated(raw$gene_Ensembl), ]
mat <- as.matrix(raw[, 4:35]); rownames(mat) <- raw$gene_Ensembl
storage.mode(mat) <- "double"; mat <- log2(mat + 1)
lines <- c("G44","G146","G157","G816","G33","G34","G62","G88")
mk <- function(trt, hyp) paste0(lines, "_", trt, if (hyp) "_H" else "")
markers <- c("GPX4","SLC7A11","CHAC1","HMOX1","FTH1","SLC40A1","ACSL4","LPCAT3","NFE2L2")
grp4 <- c(rep("Control", 8), rep("Hypoxia", 8), rep("RSL3", 8), rep("RSL3+Hypoxia", 8))
mk_long <- do.call(rbind, lapply(markers, function(g) {
  data.frame(gene = g, group = grp4, line = rep(lines, 4),
             value = as.numeric(mat[g, c(mk("ctr", FALSE), mk("ctr", TRUE), mk("treat", FALSE), mk("treat", TRUE))]))
}))
mk_long$group <- factor(mk_long$group, levels = c("Control","Hypoxia","RSL3","RSL3+Hypoxia"))
mk_long$gene <- factor(mk_long$gene, levels = markers)
pv <- do.call(rbind, lapply(markers, function(g) {
  z <- mk_long[mk_long$gene == g, ]
  p1 <- t.test(z$value[z$group == "RSL3"], z$value[z$group == "Control"], paired = TRUE)$p.value
  p2 <- t.test(z$value[z$group == "RSL3+Hypoxia"], z$value[z$group == "Hypoxia"], paired = TRUE)$p.value
  data.frame(gene = g, p1 = p1, p2 = p2)
}))
pv$p1_adj <- p.adjust(pv$p1, "BH"); pv$p2_adj <- p.adjust(pv$p2, "BH")
an <- do.call(rbind, lapply(markers, function(g) {
  z <- mk_long[mk_long$gene == g, ]; r <- pv[pv$gene == g, ]
  data.frame(gene = g, y = max(z$value) + 0.25 * diff(range(z$value)),
             lab = paste0("RSL3 vs Ctrl ", star(r$p1_adj), "\nRSL3+Hyp vs Hyp ", star(r$p2_adj)))
}))
an$gene <- factor(an$gene, levels = markers)
p_mk <- ggplot(mk_long, aes(x = group, y = value, fill = group)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3) +
  geom_jitter(width = 0.12, size = 0.8, alpha = 0.7) +
  geom_text(data = an, aes(x = 1, y = y, label = lab), inherit.aes = FALSE,
            size = 2.5, hjust = 0, vjust = 1, lineheight = 0.9) +
  facet_wrap(~ gene, scales = "free_y", ncol = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.42))) +
  scale_fill_manual(values = c(Control = "#7F8C8D", Hypoxia = "#2E86C1", RSL3 = "#C0392B", `RSL3+Hypoxia` = "#8E44AD")) +
  labs(x = NULL, y = "log2(normalized count + 1)", title = "GSE243848: canonical ferroptosis markers") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none")
save_both(p_mk, "Perturb_markers", 10, 8)

# ============================================================
# 5. Single-cell / Neftel / TCGA molecular marker violin-panels
# ============================================================
obj <- readRDS("data/processed/GSE84465_seurat.rds")
meta <- obj@meta.data
kw <- kruskal.test(meta$Ferroptosis1 ~ factor(meta$cell_type))$p.value
p_vln <- ggplot(meta, aes(x = factor(cell_type, levels = c("Myeloid","Malignant","Oligodendrocyte","Astrocyte","Pericyte","Neuron")),
                          y = Ferroptosis1, fill = cell_type)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.3) +
  geom_boxplot(width = 0.14, fill = "white", outlier.size = 0.35, linewidth = 0.3) +
  scale_fill_manual(values = scales::hue_pal()(6), guide = "none") +
  labs(x = NULL, y = "Ferroptosis score",
       title = "Ferroptosis score distribution",
       subtitle = paste0("Kruskal-Wallis P ", format.pval(kw, digits = 2, eps = 1e-16))) +
  theme_bw(base_size = 11)
save_both(p_vln, "scRNA_ferroptosis_violin", 7.2, 4.4)

# malignant GSE84465 violin
dat <- GetAssayData(obj, layer = "data")
core <- c("KIF20A","TIMP1","CAPG","HOTAIR","STEAP3","GALNT14","GLS2")
core <- intersect(core, rownames(obj))
z <- t(scale(t(as.matrix(dat[core, , drop = FALSE])))); z[is.na(z)] <- 0
obj$core_score <- colMeans(z)
mal <- subset(obj, subset = cell_type == "Malignant")
mlt <- data.frame(core_score = mal$core_score, ferroptosis = mal$Ferroptosis1)
mlt$group <- factor(ifelse(mlt$core_score > median(mlt$core_score), "Core-high", "Core-low"),
                    levels = c("Core-low", "Core-high"))
wp <- wilcox.test(ferroptosis ~ group, mlt)$p.value
p_mal <- ggplot(mlt, aes(x = group, y = ferroptosis, fill = group)) +
  geom_violin(scale = "width", trim = TRUE) + geom_boxplot(width = 0.15, fill = "white") +
  scale_fill_manual(values = c(`Core-low` = "#2E86C1", `Core-high` = "#C0392B"), guide = "none") +
  labs(x = NULL, y = "Ferroptosis score", title = "Malignant cells only (GSE84465)",
       subtitle = paste0("Wilcoxon P ", format.pval(wp, digits = 2, eps = 1e-16))) +
  theme_bw(base_size = 11)
save_both(p_mal, "scRNA_malignant_core_vs_ferroptosis", 5.4, 4.6)

# Neftel
cells <- readRDS("data/processed/neftel_cells_scores.rds")
cells <- as.data.frame(cells)
cells$CellAssignment <- factor(cells$CellAssignment, levels = c("Malignant","Macrophage","Oligodendrocyte","T-cell"))
kw <- kruskal.test(cells$ferroptosis_score ~ cells$CellAssignment)$p.value
base_theme <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
p3 <- ggplot(cells, aes(CellAssignment, ferroptosis_score, fill = CellAssignment)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.3) +
  geom_boxplot(width = 0.12, fill = "white", outlier.size = 0.4, linewidth = 0.3) +
  scale_fill_manual(values = c(Malignant = "#386CB0", Macrophage = "#E41A1C",
                               Oligodendrocyte = "#4DAF4A", `T-cell` = "#984EA3"), guide = "none") +
  labs(x = NULL, y = "Ferroptosis score (mean z, 515 FerrDb genes)",
       title = "Ferroptosis activity by cell class (GSE131928)",
       subtitle = paste0("Kruskal-Wallis P ", format.pval(kw, digits = 2, eps = 1e-16))) + base_theme
save_both(p3, "Neftel_ferroptosis_by_celltype", 5.6, 4.4)

mal <- cells[cells$CellAssignment == "Malignant", ]
mal$core_group <- factor(ifelse(mal$core_score > median(mal$core_score), "Core-high", "Core-low"),
                         levels = c("Core-low", "Core-high"))
wp <- wilcox.test(ferroptosis_score ~ core_group, data = mal)$p.value
ct_res <- suppressWarnings(cor.test(mal$core_score, mal$ferroptosis_score, method = "spearman"))
p4 <- ggplot(mal, aes(core_group, ferroptosis_score, fill = core_group)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.3) +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.4, linewidth = 0.3) +
  scale_fill_manual(values = c(`Core-low` = "#2E86C1", `Core-high` = "#C0392B"), guide = "none") +
  labs(x = NULL, y = "Ferroptosis score",
       title = "Malignant cells (GSE131928)",
       subtitle = sprintf("Spearman rho = %.3f, P = %.2g; Wilcoxon P %.2g",
                          ct_res$estimate, ct_res$p.value, wp)) + base_theme
save_both(p4, "Neftel_malignant_core_vs_ferroptosis", 6.0, 4.6)

# TCGA risk by molecular marker: add numeric P to facets
e <- readRDS("data/processed/TCGA_expr.rds")
su <- read.csv("data/processed/TCGA_molecular_subtype.csv", stringsAsFactors = FALSE)
z <- sapply(m$genes, function(g) (e[g, ] - m$mu[g]) / m$sds[g])
risk <- as.numeric(z %*% m$beta)
d <- data.frame(sample = cli$sample, patient = cli$patient, cohort = cli$cohort,
                age = as.numeric(cli$age), sex = cli$sex, grade = cli$grade,
                risk = risk[match(cli$sample, colnames(e))], stringsAsFactors = FALSE)
d <- d[is.finite(d$risk), ]
d$grade <- factor(d$grade, levels = c("II","III","IV"))
su <- su[!duplicated(su$patient), ]
d <- merge(d, su[, c("patient", "subtype")], by = "patient", all.x = TRUE)
d$idh <- NA_character_; d$codel <- NA_character_
d$idh[grepl("IDHmut", d$subtype)] <- "Mutant"
d$idh[d$subtype %in% c("LGG_IDHwt","GBM_IDHwt")] <- "Wildtype"
d$codel[grepl("non-codel", d$subtype)] <- "Non-codel"
d$codel[d$subtype %in% "LGG_IDHmut-codel"] <- "Codel"
d$codel[d$subtype %in% c("LGG_IDHwt","GBM_IDHwt")] <- "Non-codel"
d$idh <- factor(d$idh, levels = c("Wildtype","Mutant"))
d$codel <- factor(d$codel, levels = c("Non-codel","Codel"))
assoc <- read.csv("results/tables/tcga_molecular_association.csv", stringsAsFactors = FALSE)
p_idh <- assoc$wilcox_risk_P[assoc$marker == "idh"][1]
p_codel <- assoc$wilcox_risk_P[assoc$marker == "codel"][1]
p_grade <- assoc$wilcox_risk_P[assoc$marker == "grade"][1]
pd <- pivot_longer(d, cols = c(idh, codel, grade), names_to = "marker", values_to = "level") %>%
  filter(!is.na(level))
pd$marker <- factor(pd$marker, levels = c("idh","codel","grade"),
                    labels = c("IDH mutation","1p/19q codeletion","WHO grade"))
labs_fac <- c("IDH mutation" = paste0("IDH mutation\nWilcoxon P ", format.pval(p_idh, digits = 2, eps = 1e-16)),
              "1p/19q codeletion" = paste0("1p/19q codeletion\nWilcoxon P ", format.pval(p_codel, digits = 2, eps = 1e-16)),
              "WHO grade" = paste0("WHO grade\nKruskal-Wallis P ", format.pval(p_grade, digits = 2, eps = 1e-16)))
p1 <- ggplot(pd, aes(x = level, y = risk, fill = level)) +
  geom_violin(alpha = 0.35, colour = NA, trim = TRUE) +
  geom_boxplot(width = 0.25, outlier.size = 0.6) +
  facet_wrap(~ marker, scales = "free_x", labeller = as_labeller(labs_fac)) +
  labs(title = "Risk score by molecular marker (TCGA)", x = NULL, y = "Risk score") +
  theme_bw(base_size = 12) + theme(legend.position = "none")
save_both(p1, "Tcga_risk_by_marker", 12, 4.5)

cat("done\n")
