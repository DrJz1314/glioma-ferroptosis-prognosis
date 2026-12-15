# ============================================================
# 26_extra_vector_panels.R
# 目的：为 8 张主图补做矢量 PDF 面板（workflow、ML、drug）
# 运行：HOME="$PWD/.home" Rscript -e 'source("scripts/26_vector_wrapper.R"); source("scripts/26_extra_vector_panels.R")'
# ============================================================
suppressPackageStartupMessages({
  library(survival); library(glmnet); library(ggplot2); library(gridExtra)
  library(grid); library(data.table)
})
set.seed(2026)
OUT <- "results/figures_vector"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---------------- 1. Workflow diagram (vector, compact) ----------------
source("scripts/39_rebuild_workflow.R")

# ---------------- 2. LASSO-Cox panels ----------------
expr <- readRDS("data/processed/TCGA_expr.rds")
cli  <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
cand <- read.csv("results/tables/candidate_genes.csv", stringsAsFactors = FALSE)
genes <- intersect(cand$symbol, rownames(expr))
x <- t(expr[genes, cli$sample, drop = FALSE]); colnames(x) <- genes
y <- Surv(cli$OS / 30.44, cli$status)
X <- as.matrix(x)
set.seed(2026)
cvfit <- cv.glmnet(X, y, family = "cox", alpha = 1, nfolds = 10)
pdf(file.path(OUT, "ML_lasso_cv.pdf"), width = 10, height = 8, useDingbats = FALSE)
par(mfrow = c(1, 2))
plot(cvfit); title("LASSO-Cox 10-fold CV", line = 2.5)
plot(cvfit$glmnet.fit, xvar = "lambda", label = FALSE)
abline(v = log(cvfit$lambda.min), lty = 2, col = "red")
title("Coefficient paths")
dev.off()

# ---------------- 3. ML importance / bootstrap / votes ----------------
imp_rf  <- read.csv("results/tables/ml_rsf_importance.csv", stringsAsFactors = FALSE)
imp_xgb <- read.csv("results/tables/ml_xgb_importance.csv", stringsAsFactors = FALSE)
freq_df <- read.csv("results/tables/ml_bootstrap_freq.csv", stringsAsFactors = FALSE)
votes   <- read.csv("results/tables/ml_votes.csv", stringsAsFactors = FALSE)

p1 <- ggplot(head(imp_rf[order(-imp_rf$importance), ], 25), aes(x = reorder(gene, importance), y = importance)) +
  geom_col(fill = "#C0392B") + coord_flip() + labs(x = NULL, y = "Permutation importance", title = "RSF") +
  theme_bw(base_size = 11)
p2 <- ggplot(head(imp_xgb[order(-imp_xgb$Gain), ], 25), aes(x = reorder(gene, Gain), y = Gain)) +
  geom_col(fill = "#2E86C1") + coord_flip() + labs(x = NULL, y = "Gain", title = "XGBoost") +
  theme_bw(base_size = 11)
p3 <- ggplot(head(freq_df[order(-freq_df$freq), ], 25), aes(x = reorder(gene, freq), y = freq)) +
  geom_col(fill = ifelse(head(freq_df[order(-freq_df$freq), ], 25)$freq >= 0.6, "#27AE60", "grey70")) +
  geom_hline(yintercept = 0.6, linetype = "dashed") + coord_flip() +
  labs(x = NULL, y = "Selection frequency", title = "LASSO stability (100 bootstraps)") + theme_bw(base_size = 11)
pdf(file.path(OUT, "ML_importance.pdf"), width = 12.5, height = 6.5, useDingbats = FALSE)
gridExtra::grid.arrange(p1, p2, ncol = 2); dev.off()
pdf(file.path(OUT, "ML_bootstrap.pdf"), width = 8, height = 7.3, useDingbats = FALSE)
print(p3); dev.off()

vp <- votes[votes$n_methods > 0, ]
vp$gene <- factor(vp$gene, levels = rev(vp$gene[order(vp$n_methods, vp$bootstrap)]))
p_votes <- ggplot(vp, aes(x = gene)) +
  geom_point(aes(y = "Uni-Cox", shape = univariate == 1, colour = univariate == 1), size = 3) +
  geom_point(aes(y = "LASSO", shape = lasso == 1, colour = lasso == 1), size = 3) +
  geom_point(aes(y = "RSF", shape = rsf == 1, colour = rsf == 1), size = 3) +
  geom_point(aes(y = "XGBoost", shape = xgb == 1, colour = xgb == 1), size = 3) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), guide = "none") +
  scale_colour_manual(values = c(`FALSE` = "grey75", `TRUE` = "#C0392B"), guide = "none") +
  coord_flip() + labs(x = NULL, y = NULL, title = "Genes selected by each method") + theme_bw(base_size = 9)
pdf(file.path(OUT, "ML_votes.pdf"), width = 11, height = 7.5, useDingbats = FALSE)
print(p_votes); dev.off()

# ---------------- 4. Drug sensitivity panels ----------------
m <- readRDS("results/model/cox_model.rds")
cli$risk <- 0
for (k in seq_along(m$genes)) {
  g <- m$genes[k]
  cli$risk <- cli$risk + (as.numeric(expr[g, cli$sample]) - m$mu[g]) / m$sds[g] * m$beta[k]
}
cli$group <- factor(ifelse(cli$risk > m$cut_off, "High", "Low"), levels = c("Low", "High"))
ic_df <- read.csv("results/tables/drug_IC50_predicted.csv", check.names = FALSE, row.names = 1)
ic <- as.matrix(ic_df)
grp <- cli$group[match(rownames(ic), cli$sample)]
res <- read.csv("results/tables/drug_risk_diff.csv", stringsAsFactors = FALSE)
top <- rbind(head(res[res$delta < 0, ], 10), head(res[res$delta > 0, ], 10))
top$label <- sub("_[0-9]+$", "", top$drug)
top$dir <- ifelse(top$delta < 0, "High risk more sensitive", "High risk less sensitive")
long <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) {
  d <- top$drug[i]
  data.frame(drug = d, label = top$label[i], dir = top$dir[i], group = grp, ic50 = as.numeric(ic[, d]))
}))
long$label <- factor(long$label, levels = unique(long$label[order(long$dir, long$ic50)]))
p_sens <- ggplot(long[long$dir == "High risk more sensitive", ], aes(x = group, y = ic50, fill = group)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3) + facet_wrap(~ label, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
  labs(x = NULL, y = "Predicted IC50 (ln)", title = "Drugs more sensitive in high-risk group") +
  theme_bw(base_size = 9) + theme(legend.position = "none")
p_res <- ggplot(long[long$dir == "High risk less sensitive", ], aes(x = group, y = ic50, fill = group)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3) + facet_wrap(~ label, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = c(Low = "#2E86C1", High = "#C0392B")) +
  labs(x = NULL, y = "Predicted IC50 (ln)", title = "Drugs less sensitive in high-risk group") +
  theme_bw(base_size = 9) + theme(legend.position = "none")
p_delta <- ggplot(head(res[order(res$P_adj), ], 20),
                  aes(x = delta, y = reorder(sub("_[0-9]+$", "", drug), delta), fill = delta < 0)) +
  geom_col() + scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "#2E86C1"), guide = "none") +
  geom_vline(xintercept = 0) + labs(x = "High - Low (ln IC50)", y = NULL,
  title = "Top 20 drugs by risk-group difference") + theme_bw(base_size = 10)
pdf(file.path(OUT, "Drug_high_sensitive.pdf"), width = 10.5, height = 5.6, useDingbats = FALSE); print(p_sens); dev.off()
pdf(file.path(OUT, "Drug_high_resistant.pdf"), width = 10.5, height = 5.6, useDingbats = FALSE); print(p_res); dev.off()
pdf(file.path(OUT, "Drug_delta_bar.pdf"), width = 7.6, height = 6.0, useDingbats = FALSE); print(p_delta); dev.off()
cat("extra vector panels done\n")
