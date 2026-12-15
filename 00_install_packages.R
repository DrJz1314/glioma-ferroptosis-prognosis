# ============================================================
# 00_install_packages.R
# 用途：一次性安装本课题第一阶段需要的全部 R 包
# 用法：在 RStudio 中打开本文件，全选（Cmd+A），点 Run（Cmd+Return）
#       或者直接在 Console 里输入：source("scripts/00_install_packages.R")
# 预计耗时：首次 40~120 分钟（要在本机编译，属正常现象）
# 特点：可以反复运行。已装好的会自动跳过，中断后重跑会接着装。
# ============================================================

# ---------- 1. 基本设置 ----------
options(repos = c(CRAN = "https://cloud.r-project.org"))  # 官方镜像，稳定
options(timeout = 1200)      # 单包下载超时 20 分钟（国内网络有时慢）
options(Ncpus = max(1, parallel::detectCores() - 1))  # 多核编译，省时间

log_dir <- "results/logs"
if (!dir.exists(log_dir)) dir.create(log_dir, recursive = TRUE)
log_file <- file.path(log_dir, "install_log.txt")

say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
}

# ---------- 1.5 安装位置：优先装进项目内的 Rlibs ----------
# 原因：系统库 /Library/Frameworks/... 和用户库 ~/Library/R/... 都需要管理员权限，
# 装进项目文件夹不需要任何权限，也方便整包拷给别人复现。
lib <- file.path(getwd(), "Rlibs")
if (!dir.exists(lib)) dir.create(lib, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))

say("==== 开始安装：", format(Sys.time()), " ====")
say("R 版本：", R.version.string)
say("安装库路径：", .libPaths()[1])

# ---------- 2. 先装 BiocManager（其他包的“总开关”） ----------
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  say("正在安装 BiocManager ...")
  install.packages("BiocManager", lib = lib)
}
say("Bioconductor 版本：", as.character(BiocManager::version()))

# ---------- 3. 包清单 ----------
# CRAN 包：常规统计与画图
pkgs_cran <- c(
  "BiocManager",
  "data.table", "tidyverse", "readr", "openxlsx",
  "ggplot2", "ggpubr", "ggrepel", "patchwork", "pheatmap",
  "RColorBrewer", "corrplot", "VennDiagram", "UpSetR",
  "survival", "survminer", "timeROC", "rms", "dcurves",
  "glmnet", "randomForest", "caret", "e1071", "xgboost", "Boruta",
  "WGCNA", "msigdbr", "matrixStats"
)

# Bioconductor 包：芯片/测序数据处理与富集
pkgs_bioc <- c(
  "GEOquery", "limma", "affy", "oligo", "preprocessCore",
  "AnnotationDbi", "org.Hs.eg.db", "hgu133plus2.db", "hgu133a.db",
  "DESeq2", "edgeR", "sva",
  "clusterProfiler", "enrichplot", "DOSE", "fgsea", "GSVA",
  "ComplexHeatmap"
)

# ---------- 4. 逐个安装（失败不中断，最后汇总） ----------
installed_now <- rownames(installed.packages())
need_cran <- setdiff(pkgs_cran, installed_now)
need_bioc <- setdiff(pkgs_bioc, installed_now)

say("")
say("CRAN 需安装 ", length(need_cran), " 个：", paste(need_cran, collapse = ", "))
say("Bioc 需安装 ", length(need_bioc), " 个：", paste(need_bioc, collapse = ", "))
say("")

failed <- character(0)

if (length(need_cran) > 0) {
  for (p in need_cran) {
    say("[CRAN] 正在安装：", p, "  (", format(Sys.time(), "%H:%M:%S"), ")")
    ok <- tryCatch({
      install.packages(p, lib = lib, dependencies = TRUE, quiet = TRUE)
      requireNamespace(p, lib.loc = lib, quietly = TRUE)
    }, error = function(e) { say("  失败：", conditionMessage(e)); FALSE })
    if (!isTRUE(ok)) failed <- c(failed, p)
  }
}

if (length(need_bioc) > 0) {
  for (p in need_bioc) {
    say("[Bioc] 正在安装：", p, "  (", format(Sys.time(), "%H:%M:%S"), ")")
    ok <- tryCatch({
      BiocManager::install(p, lib = lib, update = FALSE, ask = FALSE, quiet = TRUE)
      requireNamespace(p, lib.loc = lib, quietly = TRUE)
    }, error = function(e) { say("  失败：", conditionMessage(e)); FALSE })
    if (!isTRUE(ok)) failed <- c(failed, p)
  }
}

# ---------- 5. 结果汇总 ----------
say("")
say("==== 安装结束：", format(Sys.time()), " ====")
if (length(failed) == 0) {
  say("全部安装成功。请继续运行 scripts/00_check_env.R 做最后确认。")
} else {
  say("以下包安装失败（共 ", length(failed), " 个）：", paste(failed, collapse = ", "))
  say("处理办法：① 直接重跑本脚本（已装的会跳过）；② 若仍失败，把上面 finally 之前的报错行复制给 AI 助手。")
}

# 把已安装版本记录一份，写论文方法学时要引用
ip <- installed.packages(lib.loc = .libPaths())[, c("Package", "Version")]
write.csv(ip, file.path(log_dir, "installed_packages.csv"), row.names = FALSE)
say("包清单已保存：", file.path(log_dir, "installed_packages.csv"))
