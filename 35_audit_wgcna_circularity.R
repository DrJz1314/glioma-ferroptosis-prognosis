# ============================================================
# 35_audit_wgcna_circularity.R
# 目的：检查 WGCNA 中“铁死亡评分由 FerrDb 基因构建、随后又与 FerrDb 基因求交”
#       是否造成循环/推高相关性。策略：把 7 个核心基因或全部 41 个候选基因
#       从铁死亡评分中剔除，重算评分、模块-性状相关与候选基因的 GS。
# ============================================================
suppressPackageStartupMessages({
  library(WGCNA); library(GSVA); library(data.table); library(ggplot2)
})
options(stringsAsFactors = FALSE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(paste0(...), "\n")

w <- readRDS("results/wgcna/GSE4290_wgcna.rds")
datExpr <- w$datExpr
MEs <- w$MEs; traits <- w$traits
mod <- as.data.table(read.csv("results/tables/WGCNA_module_assignment.csv"))
cand <- fread("results/tables/candidate_genes.csv")
core <- fread("results/tables/core_genes.csv")
core_ml <- c("KIF20A","TIMP1","CAPG","HOTAIR","STEAP3","GALNT14","GLS2")
core_triple <- c("KIF20A","TIMP1","CAPG","STEAP3","GDF15","CDCA3","ATP6V1G2")
say("WGCNA 样本：", nrow(datExpr), "；网络基因：", ncol(datExpr))
say("候选 41：", nrow(cand), "；core_genes.csv：", nrow(core), "；三交集 7：", length(core_triple))

e_all <- readRDS("data/processed/GSE4290_expr.rds")
if (inherits(e_all, "ExpressionSet")) e_all <- Biobase::exprs(e_all)
ferr <- fread("data/metadata/ferrdb_gene_set.csv")
fg <- intersect(unique(ferr[[grep("symbol|gene", names(ferr), ignore.case = TRUE)[1]]]), rownames(e_all))
fg <- intersect(fg, rownames(e_all))
samples <- rownames(datExpr)
e_sub <- e_all[, samples, drop = FALSE]

score_orig <- as.numeric(gsva(ssgseaParam(e_sub, list(f = fg)), verbose = FALSE)[1, ])
score_nocore <- as.numeric(gsva(ssgseaParam(e_sub, list(f = setdiff(fg, core_ml))), verbose = FALSE)[1, ])
score_nocore2 <- as.numeric(gsva(ssgseaParam(e_sub, list(f = setdiff(fg, core_triple))), verbose = FALSE)[1, ])
score_nocand <- as.numeric(gsva(ssgseaParam(e_sub, list(f = setdiff(fg, unique(cand$symbol)))), verbose = FALSE)[1, ])
say("FerrDb 命中：", length(fg), "；评分相关 orig vs nocore: ", round(cor(score_orig, score_nocore), 3),
    "；orig vs nocand: ", round(cor(score_orig, score_nocand), 3))

mt <- function(s) {
  m <- cor(MEs, cbind(traits[, c("grade_num", "is_GBM")], ferro = s), use = "p")
  m
}
mt_orig <- mt(score_orig); mt_nc <- mt(score_nocore); mt_ncand <- mt(score_nocand)
mk_long <- function(m, label) data.frame(
  module = rep(rownames(m), times = ncol(m)),
  trait = rep(colnames(m), each = nrow(m)),
  score = label, r = as.vector(m))
mt_long <- rbind(mk_long(mt_orig, "Original FerrDb score"),
                 mk_long(mt_nc, "Without 7 ML core genes"),
                 mk_long(mt_ncand, "Without 41 candidates"))
mt_long <- as.data.table(mt_long)
fwrite(mt_long, "results/tables/audit_wgcna_module_trait.csv")
print(mt_long[trait == "ferro"])

# kME / GS for retained genes
kME <- cor(datExpr, MEs, use = "p")
gs_orig <- as.numeric(cor(datExpr, score_orig, use = "p")); names(gs_orig) <- colnames(datExpr)
gs_nocore <- as.numeric(cor(datExpr, score_nocore, use = "p")); names(gs_nocore) <- colnames(datExpr)
gs_nocand <- as.numeric(cor(datExpr, score_nocand, use = "p")); names(gs_nocand) <- colnames(datExpr)
gs_grade <- as.numeric(cor(datExpr, traits$grade_num, use = "p")); names(gs_grade) <- colnames(datExpr)

target_colors <- sub("^ME", "", w$targets)
say("目标模块：", paste(target_colors, collapse = ", "))
mg <- as.data.table(read.csv("results/tables/WGCNA_module_genes.csv"))
mg <- mg[module %in% target_colors]
mg[, gs_nocore := gs_nocore[gene]]
mg[, gs_nocand := gs_nocand[gene]]
mg[, gs_orig_check := gs_orig[gene]]
h_orig <- mg[abs(kME) >= 0.8 & (abs(GS_grade) >= 0.5 | abs(GS_ferroptosis) >= 0.5)]
h_nc <- mg[abs(kME) >= 0.8 & (abs(GS_grade) >= 0.5 | abs(gs_nocore) >= 0.5)]
h_ncand <- mg[abs(kME) >= 0.8 & (abs(GS_grade) >= 0.5 | abs(gs_nocand) >= 0.5)]
say("hub 原定义：", nrow(h_orig), "（原表 WGCNA_hub_genes.csv 221）；去 7 核心基因后：", nrow(h_nc), "；去 41 候选后：", nrow(h_ncand))
say("重叠 orig vs nocore: ", length(intersect(h_orig$gene, h_nc$gene)), "；orig vs nocand: ", length(intersect(h_orig$gene, h_ncand$gene)))
hub_tab <- data.table(set = c("Original", "Without7core", "Without41cand"),
                      n = c(nrow(h_orig), nrow(h_nc), nrow(h_ncand)),
                      n_overlap_original = c(nrow(h_orig), length(intersect(h_orig$gene, h_nc$gene)), length(intersect(h_orig$gene, h_ncand$gene))))
fwrite(hub_tab, "results/tables/audit_wgcna_hub_overlap.csv")

# 41 candidates / 7 core correlations with original vs sensitivity scores
allg <- unique(c(cand$symbol, core_ml, core_triple))
d <- data.table(gene = allg,
                present = allg %in% colnames(datExpr),
                gs_orig = gs_orig[allg], gs_nocore = gs_nocore[allg], gs_nocand = gs_nocand[allg],
                module = mg$module[match(allg, mg$gene)],
                kME_own = mg$kME[match(allg, mg$gene)])
fwrite(d, "results/tables/audit_wgcna_candidate_gs.csv")

# 用去 7 核心基因后的评分，重新做三交集：high-confidence DEG (1626) ∩ hub_nc ∩ FerrDb
hdeg <- fread("results/tables/high_confidence_DEG.csv")
hf <- unique(hdeg$symbol)
say("high-confidence DEG：", length(hf))
tri_nc <- Reduce(intersect, list(hf, h_nc$gene, unique(ferr$Symbol)))
tri_orig <- Reduce(intersect, list(hf, h_orig$gene, unique(ferr$Symbol)))
say("三交集（原）：", length(tri_orig), " → ", paste(sort(tri_orig), collapse = ","))
say("三交集（去7核心评分）：", length(tri_nc), " → ", paste(sort(tri_nc), collapse = ","))
say("ML 7 核心在去7核心评分后是否仍是 hub：", paste(core_ml, core_ml %in% h_nc$gene, sep = "=", collapse = " "))
say("41 候选中在去7核心评分后仍为 hub 的个数：", sum(cand$symbol %in% h_nc$gene))
say("41 候选中出现在 WGCNA 5000 基因内的个数：", sum(allg %in% colnames(datExpr)))

# correlation table: candidate GS change
cand2 <- d[gene %in% cand$symbol]
say("41 候选 GS 相关（orig vs nocore，可计算者 n=", sum(!is.na(cand2$gs_orig) & !is.na(cand2$gs_nocore)), "）：",
    round(cor(cand2$gs_orig, cand2$gs_nocore, use="complete.obs"), 3),
    "；平均 |ΔGS|：", round(mean(abs(cand2$gs_nocore - cand2$gs_orig), na.rm=TRUE), 3))
print(cand2[order(-abs(gs_nocore - gs_orig))][1:10])
cat("\n模块-性状（铁死亡）原始 vs 去7核心/去41候选：\n")
print(dcast(mt_long[trait == "ferro"], module ~ score, value.var = "r"))
