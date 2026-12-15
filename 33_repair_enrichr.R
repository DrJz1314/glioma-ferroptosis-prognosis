# 33_repair_enrichr.R
# 补回被 26_vector_wrapper 重跑时因 Enrichr 超时/HTTP2 报错丢失的富集结果：
#   risk_up / DSigDB, risk_down / DGIdb_Drug_Targets_2024, risk_down / DSigDB
# 使用 curl 包（HTTP/1.1）+ 重试；重写 enrichr_drugtargets.csv、top 表与两张图（PNG+PDF）。
suppressPackageStartupMessages({ library(curl); library(jsonlite); library(ggplot2); library(data.table) })
.libPaths(c("Rlibs", .libPaths()))
dir.create("results/figures_vector", showWarnings = FALSE, recursive = TRUE)
options(stringsAsFactors = FALSE)
say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")

retry <- function(fun, n = 5, wait = 10) {
  last <- NULL
  for (i in seq_len(n)) {
    z <- tryCatch(fun(), error = function(e) { last <<- e; say("  尝试 ", i, "/", n, " 失败：", conditionMessage(e)); NULL })
    if (!is.null(z)) return(z)
    Sys.sleep(wait * i)
  }
  stop("重试失败：", if (!is.null(last)) conditionMessage(last) else "unknown")
}

enrichr_add <- function(genes, desc) {
  retry(function() {
    h <- new_handle(timeout = 300, http_version = 1)
    h <- handle_setform(h, list = paste(genes, collapse = "\n"), description = desc)
    r <- curl_fetch_memory("https://maayanlab.cloud/Enrichr/addList", handle = h)
    if (r$status_code >= 300) stop("HTTP ", r$status_code)
    fromJSON(rawToChar(r$content), simplifyVector = FALSE)
  })
}
enrichr_get <- function(uid, lib) {
  retry(function() {
    Sys.sleep(2)
    h <- new_handle(timeout = 600, http_version = 1)
    r <- curl_fetch_memory(sprintf("https://maayanlab.cloud/Enrichr/enrich?userListId=%s&backgroundType=%s", uid, lib), handle = h)
    if (r$status_code >= 300) stop("HTTP ", r$status_code)
    d <- fromJSON(rawToChar(r$content), simplifyVector = FALSE)
    v <- d[[lib]]
    if (is.null(v) || length(v) == 0) stop("empty result for ", lib)
    v
  })
}

tt <- fread("results/tables/TCGA_risk_DEG.csv")
up <- tt[adj.P.Val < 0.05 & logFC > 0.5, gene]
down <- tt[adj.P.Val < 0.05 & logFC < -0.5, gene]
old <- fread("results/tables/enrichr_drugtargets.csv")
say("现有富集行：", nrow(old))

fetch_list <- function(nm, genes, libs) {
  genes <- unique(na.omit(genes))
  say("Enrichr 提交 ", nm, "：", length(genes), " 个基因")
  add <- enrichr_add(genes, paste0("glioma_ferroptosis_repair_", nm))
  uid <- add$userListId
  out <- list()
  for (lib in libs) {
    say("  拉取 ", nm, "/", lib)
    rows <- enrichr_get(uid, lib)
    df <- do.call(rbind, lapply(rows, function(x) data.frame(
      rank = as.integer(x[[1]]), term = as.character(x[[2]]),
      p = as.numeric(x[[3]]), z = as.numeric(x[[4]]), combined = as.numeric(x[[5]]),
      genes = paste(unlist(x[[6]]), collapse = ";"), stringsAsFactors = FALSE)))
    df$list <- nm; df$library <- lib
    df$q_bh <- p.adjust(df$p, method = "BH")
    say("  ", nm, "/", lib, "：", nrow(df), " 个 term；top1=", df$term[1], " p=", signif(df$p[1], 3))
    out[[lib]] <- df
  }
  do.call(rbind, out)
}

new <- rbind(fetch_list("risk_up", up, "DSigDB"),
             fetch_list("risk_down", down, c("DGIdb_Drug_Targets_2024", "DSigDB")))
old2 <- old[!(paste(old$list, old$library) %in% paste(new$list, new$library)), ]
enr <- rbind(old2, new)
setcolorder(enr, c("rank","term","p","z","combined","genes","list","library","q_bh"))
fwrite(enr, "results/tables/enrichr_drugtargets.csv")
print(table(enr$list, enr$library))

top <- enr[, .SD[head(order(p), 15)], by = .(list, library)]
fwrite(top, "results/tables/enrichr_drugtargets_top.csv")

plot_enr <- function(list_focus, out_stem, title) {
  d <- top[list == list_focus]
  p <- ggplot(d, aes(x = combined, y = reorder(paste0(term, " [", library, "]"), combined), fill = library)) +
    geom_col() + facet_wrap(~ list, scales = "free_y") +
    labs(x = "Enrichr combined score", y = NULL, title = title) +
    theme_bw(base_size = 10) + theme(axis.text.y = element_text(size = 7))
  ggsave(file.path("results/figures", paste0(out_stem, ".png")), p, width = 9, height = 7, dpi = 300)
  ggsave(file.path("results/figures_vector", paste0(out_stem, ".pdf")), p, width = 9, height = 7,
         device = grDevices::pdf, useDingbats = FALSE)
}
plot_enr("risk_up", "Drug_target_enrichment_risk_up", "Drug-target enrichment of genes up-regulated in high-risk TCGA gliomas")
plot_enr("candidate_41", "Drug_target_enrichment_candidates", "Drug-target enrichment of the 41 candidate genes")
say("修复完成：", nrow(enr), " 行；", nrow(top), " 行 top")
