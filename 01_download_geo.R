# ============================================================
# 01_download_geo.R
# 用途：从 GEO 下载本项目要用的芯片队列（第 1 周第一步）
# 用法：先确认 00_check_env.R 显示“环境就绪”，再在 RStudio 里全选运行
# 产物：data/raw/GSE4290.rds 等 5 个 RDS 文件 + 一份下载日志
# 说明：GEO 服务器在国外，单次下载可能 1~10 分钟，属正常；失败了重跑即可，
#       已下载的文件会自动跳过（不会重复下）。
# ============================================================

# ---------- 0. 自检 ----------
if (!requireNamespace("GEOquery", quietly = TRUE)) {
  stop("缺少 GEOquery 包。请先运行 scripts/00_install_packages.R")
}
suppressPackageStartupMessages(library(GEOquery))

dir.create("data/raw", showWarnings = FALSE, recursive = TRUE)
dir.create("results/logs", showWarnings = FALSE, recursive = TRUE)
log_file <- "results/logs/download_log.txt"
say <- function(...) {
  msg <- paste0(...); cat(msg, "\n"); cat(msg, "\n", file = log_file, append = TRUE)
}

say("==== 下载开始：", format(Sys.time()), " ====")

# ---------- 1. 定义批量下载函数 ----------
# 芯片队列：同时拿到表达矩阵 + 样本信息（临床注释）
download_chip <- function(id, force = FALSE) {
  out <- file.path("data/raw", paste0(id, ".rds"))
  if (file.exists(out) && !force) {
    say("[跳过] ", id, " 已存在：", out)
    return(invisible(NULL))
  }
  say("[下载] ", id, " ... (", format(Sys.time(), "%H:%M:%S"), ")")
  res <- tryCatch(
    # 注意：GEOquery 2.x 默认返回 SummarizedExperiment，这里强制要 ExpressionSet
    GEOquery::getGEO(id, GSEMatrix = TRUE, getGPL = TRUE,
                     destdir = "data/raw", returnType = "ExpressionSet"),
    error = function(e) { say("  出错：", conditionMessage(e)); NULL }
  )
  if (is.null(res)) { say("  未下载成功，稍后可重跑本脚本"); return(invisible(NULL)) }

  # getGEO 可能返回 list（一个 GSE 有多个平台）
  # 规则：取样本数最多的那个子平台（不要合并不同平台，会引入批次效应）
  if (is.list(res) && !methods::is(res, "ExpressionSet")) {
    ns <- vapply(res, function(x) ncol(Biobase::exprs(x)), integer(1))
    say("  该数据集包含 ", length(res), " 个子平台，样本数：", paste(ns, collapse = " / "),
        "，取最大的第 ", which.max(ns), " 个")
    res <- res[[which.max(ns)]]
  }
  saveRDS(res, out)

  e <- Biobase::exprs(res); p <- Biobase::pData(res)
  say("  成功：", nrow(e), " 个基因探针 × ", ncol(e), " 个样本")
  say("  平台：", paste(unique(p$platform_id), collapse = ", "))
  say("  表型字段：", paste(head(colnames(p), 12), collapse = " | "))
  say("  已保存：", out, "  (", round(file.size(out)/1024^2, 1), " MB)")
  invisible(res)
}

# ---------- 2. 第一个：GSE4290（发现队列：157 胶质瘤 vs 23 正常） ----------
download_chip("GSE4290")

# ---------- 3. 其余芯片队列 ----------
for (id in c("GSE50161",      # 复核队列：34 GBM vs 13 正常
             "GSE16011",      # 外部验证：276 胶质瘤 vs 8 正常
             "GSE13041",      # 外部验证：267 例，含生存
             "GSE83300")) {   # 外部验证：50 例 GBM，含生存
  download_chip(id)
}

# ---------- 4. RNA-seq 队列：GSE147352 ----------
# 这类数据 GEO 往往只给 counts 表格（supplementary file），不提供 series matrix
download_supp <- function(id) {
  out_rds <- file.path("data/raw", paste0(id, "_supp.rds"))
  if (file.exists(out_rds)) { say("[跳过] ", id, " 补充文件已存在"); return(invisible(NULL)) }
  say("[下载] ", id, " 的补充文件 ...")
  f <- tryCatch(GEOquery::getGEOSuppFiles(id, baseDir = "data/raw", makeDirectory = TRUE),
                error = function(e) { say("  出错：", conditionMessage(e)); NULL })
  if (is.null(f)) return(invisible(NULL))
  say("  文件：", paste(rownames(f), collapse = ", "))
  say("  目录：data/raw/", id, "/  —— 下一步再读入（格式需按文件而定）")
}
download_supp("GSE147352")

# ---------- 5. 小结 ----------
say("")
say("==== 下载结束：", format(Sys.time()), " ====")
files <- list.files("data/raw", pattern = "\\.rds$", full.names = TRUE)
if (length(files) == 0) {
  say("没有任何文件下载成功。请检查网络后重跑；若反复失败，把报错发给助手。")
} else {
  say("已就绪的 RDS 文件：")
  for (f in files) say("  ", f, "  (", round(file.size(f)/1024^2, 1), " MB)")
  say("")
  say("下一步：运行 scripts/02_qc_chip.R 做质量检查与探针注释。")
}
