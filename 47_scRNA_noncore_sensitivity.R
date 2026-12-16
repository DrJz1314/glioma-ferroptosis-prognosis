if (!dir.exists(".home")) dir.create(".home")
Sys.setenv(HOME = normalizePath(".home"))
suppressPackageStartupMessages({ library(Seurat) })
set.seed(2026)
obj <- readRDS("data/processed/GSE84465_seurat.rds")
core <- c("KIF20A","TIMP1","CAPG","HOTAIR","STEAP3","GALNT14","GLS2")
core <- intersect(core, rownames(obj))
ferr <- read.csv("data/metadata/ferrdb_gene_set.csv")
allf <- intersect(unique(ferr[[1]]), rownames(obj))
noncore <- setdiff(allf, core)
cat("ferr all:", length(allf), " noncore:", length(noncore), "\n")
obj <- AddModuleScore(obj, features=list(noncore), name="FerroptosisNoncore", assay="RNA")
md <- obj@meta.data
mal <- md[md$cell_type=="Malignant",]
dat <- GetAssayData(obj, layer="data")
z <- t(scale(t(as.matrix(dat[core, colnames(obj), drop=FALSE])))); z[is.na(z)] <- 0
core_score <- colMeans(z)
ct_all <- suppressWarnings(cor.test(core_score[md$cell_type=="Malignant"], md$Ferroptosis1[md$cell_type=="Malignant"], method="spearman"))
ct_nc <- suppressWarnings(cor.test(core_score[md$cell_type=="Malignant"], md$FerroptosisNoncore1[md$cell_type=="Malignant"], method="spearman"))
cat("all genes rho:", ct_all$estimate, "p:", ct_all$p.value, "\n")
cat("noncore rho:", ct_nc$estimate, "p:", ct_nc$p.value, "\n")
grp <- ifelse(core_score > median(core_score), "Core-high","Core-low")
print(tapply(md$FerroptosisNoncore1[md$cell_type=="Malignant"], grp[md$cell_type=="Malignant"], mean))
cat("wilcox noncore:", wilcox.test(md$FerroptosisNoncore1[md$cell_type=="Malignant"] ~ grp[md$cell_type=="Malignant"])$p.value, "\n")
out <- data.frame(
  score = c("FerrDb_all_478","FerrDb_noncore_471"),
  rho = c(as.numeric(ct_all$estimate), as.numeric(ct_nc$estimate)),
  p = c(ct_all$p.value, ct_nc$p.value)
)
write.csv(out, "results/tables/scRNA_ferroptosis_noncore_sensitivity.csv", row.names=FALSE)
saveRDS(obj, "data/processed/GSE84465_seurat.rds")
