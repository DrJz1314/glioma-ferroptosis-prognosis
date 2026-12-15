# ============================================================
# 00_check_env.R
# 用途：体检。检查 R 版本、目录结构、以及本阶段必需的包是否齐全
# 用法：RStudio 中 Cmd+Return 全选运行，或 Console 里 source("scripts/00_check_env.R")
# 判读：最后出现 “环境就绪” 才能进入下一步；若列出“缺失”，先回去跑 00_install_packages.R
# ============================================================

cat("\n================ 环境体检 ================\n")
cat("时间：", format(Sys.time()), "\n")
cat("R 版本：", R.version.string, "\n")
cat("系统：", R.version$platform, " (", R.version$arch, ")\n", sep = "")
cat("安装库路径：", .libPaths()[1], "\n\n")

# ---------- 1. 目录检查 ----------
need_dirs <- c("data/raw", "data/processed", "data/metadata",
               "scripts", "results/tables", "results/figures",
               "results/models", "results/logs", "docs")
cat("---- 目录检查 ----\n")
for (d in need_dirs) {
  cat(if (dir.exists(d)) "[OK]  " else "[缺失] ", d, "\n", sep = "")
}
cat("\n当前工作目录：", getwd(), "\n")
if (!dir.exists("data/raw")) {
  cat("!! 工作目录不对：请在 RStudio 右下角 Files 面板进入文章1文件夹，\n")
  cat("!! 或运行 setwd('/Users/zhoujing/Documents/deepseek-harness/文章1')\n")
}
cat("\n")

# ---------- 2. 包检查 ----------
need_pkgs <- c(
  # 数据读取
  "GEOquery", "limma", "affy", "oligo", "preprocessCore", "AnnotationDbi",
  "org.Hs.eg.db", "hgu133plus2.db", "hgu133a.db", "DESeq2", "edgeR", "sva",
  # 分析与可视化
  "WGCNA", "glmnet", "randomForest", "caret", "e1071", "xgboost", "Boruta",
  "clusterProfiler", "enrichplot", "DOSE", "fgsea", "GSVA", "ComplexHeatmap",
  # 生存与画图
  "survival", "survminer", "timeROC", "rms", "dcurves",
  "ggplot2", "ggpubr", "ggrepel", "patchwork", "pheatmap",
  "RColorBrewer", "corrplot", "VennDiagram", "UpSetR",
  # 工具
  "data.table", "tidyverse", "readr", "openxlsx", "msigdbr", "matrixStats"
)

cat("---- 包检查（共 ", length(need_pkgs), " 个）----\n", sep = "")
state <- vapply(need_pkgs, function(p) requireNamespace(p, quietly = TRUE), logical(1))
have <- need_pkgs[state]; miss <- need_pkgs[!state]

# 打印成整齐的两列
for (i in seq(1, length(need_pkgs), by = 2)) {
  a <- need_pkgs[i]
  b <- if (i + 1 <= length(need_pkgs)) need_pkgs[i + 1] else ""
  cat(sprintf("%-22s %-22s\n",
              paste0(if (state[a]) "[OK] " else "[--] ", a),
              if (nzchar(b)) paste0(if (state[b]) "[OK] " else "[--] ", b) else ""))
}
cat("\n已装 ", length(have), " 个；缺失 ", length(miss), " 个。\n", sep = "")
if (length(miss) > 0) {
  cat("缺失清单：", paste(miss, collapse = ", "), "\n")
  cat("处理：运行 scripts/00_install_packages.R\n")
}

# ---------- 3. 写入体检报告 ----------
dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)
rep_file <- "results/logs/env_report.txt"
sink(rep_file)
cat("环境体检报告\n")
cat("时间：", format(Sys.time()), "\n")
cat("R：", R.version.string, "\n")
cat("库路径：", .libPaths()[1], "\n\n")
cat("缺失包：", if (length(miss)) paste(miss, collapse = ", ") else "无", "\n")
cat("\n全部已安装包与版本：\n")
print(installed.packages()[, c("Package", "Version")])
sink()

cat("\n报告已写入：", rep_file, "\n")

# ---------- 4. 总结论 ----------
cat("\n================ 结论 ================\n")
if (dir.exists("data/raw") && length(miss) == 0) {
  cat("环境就绪 ✅  可以进入下一步：scripts/01_download_geo.R\n")
} else {
  if (!dir.exists("data/raw")) cat("× 目录不全：请确认工作目录是文章1文件夹\n")
  if (length(miss) > 0) cat("× 还缺 ", length(miss), " 个包：先跑 00_install_packages.R\n", sep = "")
}
cat("====================================\n")
