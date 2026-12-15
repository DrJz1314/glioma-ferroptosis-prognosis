# ============================================================
# 08b_prep_tcga.R
# 用途：把 TCGA GBM + LGG 拼成建模用的训练集（方案 M6 的输入）
# 输入：data/raw/tcga_gbm_fpkm.tsv.gz / tcga_lgg_fpkm.tsv.gz（Xena HiSeqV2，log2(RSEM+1)）
#       data/raw/tcga_gbm_clinical.txt / tcga_lgg_clinical.txt（Xena clinicalMatrix）
# 产物：data/processed/TCGA_expr.rds（矩阵，log2 表达）
#       data/processed/TCGA_clinical.csv（sample/patient/cohort/age/sex/grade/histology/OS/status）
#       results/logs/tcga_prep_log.txt
# 要点：只保留原发肿瘤（barcode 第 14–16 位 = 01），同一患者去重，生存=死亡天数或末次随访天数
# ============================================================

suppressPackageStartupMessages(library(data.table))
dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(paste0(...), "\n")

# ---------- 1. 表达矩阵 ----------
read_xena <- function(f) {
  m <- data.table::fread(f, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE)
  rn <- m[[1]]; m <- as.matrix(m[, -1, drop = FALSE])
  rownames(m) <- rn
  m
}
gbm <- read_xena("data/raw/tcga_gbm_fpkm.tsv.gz")
lgg <- read_xena("data/raw/tcga_lgg_fpkm.tsv.gz")
say("GBM 表达：", nrow(gbm), " 基因 × ", ncol(gbm), " 样本")
say("LGG 表达：", nrow(lgg), " 基因 × ", ncol(lgg), " 样本")

# ---------- 2. 只留原发肿瘤，同一患者只留一个样本 ----------
prim <- function(m) {
  code <- substr(colnames(m), 14, 16)
  m <- m[, code == "01", drop = FALSE]
  pid <- substr(colnames(m), 1, 12)
  m <- m[, !duplicated(pid), drop = FALSE]
  m
}
gbm <- prim(gbm); lgg <- prim(lgg)
say("去除非原发/重复后：GBM ", ncol(gbm), " 例，LGG ", ncol(lgg), " 例")

# 取两者共有的基因（Xena 两张表基因数略有差异）
common <- intersect(rownames(gbm), rownames(lgg))
expr <- cbind(gbm[common, , drop = FALSE], lgg[common, , drop = FALSE])
say("合并后（共有基因）：", nrow(expr), " 基因 × ", ncol(expr), " 样本")

# 同 symbol 多行（如 "?"、重复注释）合并：保留方差最大的一行
if (any(duplicated(rownames(expr)))) {
  v <- apply(expr, 1, var, na.rm = TRUE)
  o <- order(rownames(expr), -v)
  expr <- expr[o, ][!duplicated(rownames(expr)[o]), ]
  say("重复 symbol 合并后：", nrow(expr), " 基因")
}

# ---------- 3. 临床表 ----------
read_clin <- function(f, cohort) {
  d <- data.table::fread(f, sep = "\t", header = TRUE, data.table = FALSE,
                         check.names = FALSE, na.strings = c("", "NA", "[Not Available]", "[Unknown]"))
  keep <- intersect(c("sampleID", "sample_type", "vital_status", "days_to_death",
                      "days_to_last_followup", "age_at_initial_pathologic_diagnosis",
                      "gender", "histological_type", "neoplasm_histologic_grade",
                      "bcr_patient_barcode", "prior_glioma"), colnames(d))
  # 两张表的列不完全一致（LGG 有 neoplasm_histologic_grade，GBM 没有），先补齐再返回
  all_cols <- c("sampleID", "sample_type", "vital_status", "days_to_death",
                "days_to_last_followup", "age_at_initial_pathologic_diagnosis",
                "gender", "histological_type", "neoplasm_histologic_grade",
                "bcr_patient_barcode", "prior_glioma")
  for (cc in setdiff(all_cols, colnames(d))) d[[cc]] <- NA
  d <- d[, all_cols, drop = FALSE]
  d$cohort <- cohort
  d
}
clin <- rbind(read_clin("data/raw/tcga_gbm_clinical.txt", "GBM"),
              read_clin("data/raw/tcga_lgg_clinical.txt", "LGG"))
say("临床表原始行数：", nrow(clin), "；有生存状态的行：", sum(!is.na(clin$vital_status)))

# 只保留表达矩阵里存在的样本
clin <- clin[clin$sampleID %in% colnames(expr), ]
say("与表达矩阵匹配的样本：", nrow(clin))

# 生存时间与状态
# Xena 的取值是 DECEASED / LIVING（不是 Dead/Alive），别按 Dead 匹配
vs <- tolower(as.character(clin$vital_status))
clin$status <- ifelse(grepl("dead|deceased", vs), 1,
               ifelse(grepl("alive|living", vs), 0, NA))
d_death <- suppressWarnings(as.numeric(clin$days_to_death))
d_last  <- suppressWarnings(as.numeric(clin$days_to_last_followup))
clin$OS <- ifelse(clin$status == 1, d_death, d_last)
say("死亡者缺 days_to_death：", sum(clin$status == 1 & is.na(clin$OS)),
    "；存活者缺 days_to_last_followup：", sum(clin$status == 0 & is.na(clin$OS)))

# 分级：GBM 一律 IV；LGG 用 neoplasm_histologic_grade 映射
# LGG 的字段取值是 G2 / G3（不是 "WHO Grade II"），GBM 没有这个字段，统一按 IV 处理
clin$grade <- NA_character_
g <- toupper(trimws(as.character(clin$neoplasm_histologic_grade)))
clin$grade[g %in% c("G2", "2", "II", "WHO GRADE II")]  <- "II"
clin$grade[g %in% c("G3", "3", "III", "WHO GRADE III")] <- "III"
clin$grade[clin$cohort == "GBM"] <- "IV"

clin$age <- suppressWarnings(as.numeric(clin$age_at_initial_pathologic_diagnosis))
clin$sex <- as.character(clin$gender)
clin$histology <- as.character(clin$histological_type)
clin$patient <- substr(clin$sampleID, 1, 12)

# ---------- 4. 清洗规则（写进方法，别偷偷丢样本） ----------
n0 <- nrow(clin)
clin <- clin[!is.na(clin$status) & !is.na(clin$OS), ]
say("缺生存信息剔除：", n0 - nrow(clin))
n1 <- nrow(clin)
clin <- clin[clin$OS > 0, ]
say("生存时间 ≤0 剔除：", n1 - nrow(clin))
n2 <- nrow(clin)
clin <- clin[is.na(clin$prior_glioma) | clin$prior_glioma %in% c("NO", "No", "no"), ]
say("既往胶质瘤剔除：", n2 - nrow(clin))
say("最终训练集：", nrow(clin), " 例（GBM ", sum(clin$cohort == "GBM"),
    " / LGG ", sum(clin$cohort == "LGG"), "）")
say("事件数（死亡）：", sum(clin$status == 1), "；删失：", sum(clin$status == 0))
say("随访中位（天）：", round(median(clin$OS)), "；范围：", round(min(clin$OS)), "–", round(max(clin$OS)))
say("年龄缺失：", sum(is.na(clin$age)), "；分级缺失：", sum(is.na(clin$grade)))

# ---------- 5. 保存 ----------
expr <- expr[, clin$sampleID, drop = FALSE]
stopifnot(identical(colnames(expr), clin$sampleID))
saveRDS(expr, "data/processed/TCGA_expr.rds")
cli_out <- clin[, c("sampleID", "patient", "cohort", "age", "sex", "grade", "histology", "OS", "status")]
colnames(cli_out)[1] <- "sample"
write.csv(cli_out, "data/processed/TCGA_clinical.csv", row.names = FALSE)

# ---------- 6. 日志 + 验收 ----------
sink("results/logs/tcga_prep_log.txt")
say("TCGA 训练集准备日志 ", format(Sys.time()))
say("基因数：", nrow(expr), "；样本数：", ncol(expr))
print(table(cli_out$cohort, cli_out$status))
print(table(cli_out$grade, useNA = "ifany"))
print(summary(cli_out$OS))
sink()

say("")
say("---- 验收 ----")
say("1) 训练集应有 600 例左右（GBM ~150 + LGG ~500），事件数 200 以上；")
say("2) OS 中位数在 400–800 天量级（GBM 短、LGG 长，合并后居中）；")
say("3) 分级只有 II/III/IV 三类，无 NA 堆积。")
say("下一步：Rscript scripts/10_ml_screen.R")
