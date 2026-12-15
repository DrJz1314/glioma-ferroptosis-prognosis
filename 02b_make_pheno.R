# ============================================================
# 02b_make_pheno.R
# 用途：把 GSE4290 的样本注释整理成一张干净的分组表（后面 03/04/WGCNA 都用它）
# 背景：GSE4290 的分组信息藏在 source_name_ch1（glioma/epilepsy patient）和
#       characteristics_ch1（"Histopathological diagnostic: glioblastoma, grade 4"）里，
#       直接 grep "normal" 会漏掉 —— 所以单独建一张表，只解释一次。
# 产物：data/processed/GSE4290_pheno.csv
# ============================================================

.libPaths(c("Rlibs", .libPaths()))
suppressPackageStartupMessages(library(Biobase))

es <- readRDS("data/raw/GSE4290.rds")
p  <- pData(es)

src  <- as.character(p$source_name_ch1)
diag <- as.character(p$characteristics_ch1)

pheno <- data.frame(
  sample    = rownames(p),
  title     = p$title,
  source    = src,
  diagnosis = sub("^Histopathological diagnostic:\\s*", "", diag),
  stringsAsFactors = FALSE
)

# 1) 分组：glioma patient = 肿瘤；epilepsy patient = 非肿瘤对照
pheno$group <- NA_character_
pheno$group[grepl("glioma patient", src, ignore.case = TRUE)]   <- "Glioma"
pheno$group[grepl("epilepsy patient", src, ignore.case = TRUE)] <- "Normal"
# 2) 4 例 "Brain tissue from patient" 且诊断为空 —— 无法判定，标记为 Exclude
pheno$group[is.na(pheno$group)] <- "Exclude"

# 3) 分级：从诊断字符串里取阿拉伯数字等级，再统一成 WHO II/III/IV
has_gr <- grepl("grade\\s*[0-9]", pheno$diagnosis)
gr <- rep(NA_integer_, nrow(pheno))
gr[has_gr] <- as.integer(sub(".*grade\\s*([0-9]+).*", "\\1", pheno$diagnosis[has_gr]))
pheno$grade_num <- gr
pheno$grade <- ifelse(is.na(gr), NA_character_,
                      ifelse(gr %in% c(1, 2), "II",
                             ifelse(gr == 3, "III", ifelse(gr >= 4, "IV", NA))))

# 4) 组织学类型（去掉 ", grade X" 之后的纯病名）
pheno$histology <- trimws(sub(",?\\s*grade\\s*[0-9IV]+.*$", "", pheno$diagnosis))
pheno$histology[pheno$group == "Normal"] <- "non-tumor"
pheno$histology[pheno$group == "Exclude"] <- NA

cat("==== GSE4290 分组统计 ====\n")
print(table(pheno$group, useNA = "ifany"))
cat("\n肿瘤样本的分级构成：\n")
print(table(pheno$grade[pheno$group == "Glioma"], useNA = "ifany"))
cat("\n组织学类型：\n")
print(table(pheno$histology, useNA = "ifany"))

# 5) 与方案 Table 1 的预期对照（77 GBM / 45 WHO II / 31 WHO III / 23 正常 / 4 未分级）
exp <- c(GBM_IV = 77, WHO_II = 45, WHO_III = 31, Normal = 23, Unclassified = 4)
obs <- c(GBM_IV = sum(pheno$grade == "IV", na.rm = TRUE),
         WHO_II = sum(pheno$grade == "II", na.rm = TRUE),
         WHO_III = sum(pheno$grade == "III", na.rm = TRUE),
         Normal = sum(pheno$group == "Normal"),
         Unclassified = sum(pheno$group == "Exclude"))
cat("\n==== 与方案预期对照 ====\n")
print(rbind(方案预期 = exp, 实际 = obs))

dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
write.csv(pheno, "data/processed/GSE4290_pheno.csv", row.names = FALSE)
cat("\n已写入 data/processed/GSE4290_pheno.csv（", nrow(pheno), " 行）\n")
cat("下一步：Rscript scripts/02_qc_chip.R  （它会自动读这张表来画 PCA）\n")
