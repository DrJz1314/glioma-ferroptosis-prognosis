# ============================================================
# 22_drug_target.R
# 用途：药物靶点富集（DGIdb 直接互作 + Enrichr DGIdb/DSigDB 富集 + 候选药靶点风险方向）
# 产出：TCGA 风险分组 DEG、DGIdb 互作表、Enrichr 富集表、候选药靶点 logFC 对齐表、图
# ============================================================
suppressPackageStartupMessages({
  library(limma); library(httr); library(jsonlite); library(ggplot2)
})
options(stringsAsFactors = FALSE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(paste0(...), "\n")

# ---------- 1. TCGA 风险分组 DEG（High vs Low） ----------
expr <- readRDS("data/processed/TCGA_expr.rds")
cli  <- read.csv("data/processed/TCGA_clinical.csv", stringsAsFactors = FALSE)
m    <- readRDS("results/model/cox_model.rds")
dat  <- data.frame(sample = cli$sample)
for (g in m$genes) dat[[paste0("z_", g)]] <- as.numeric((expr[g, cli$sample] - m$mu[g]) / m$sds[g])
risk <- as.numeric(predict(m$cox, newdata = dat, type = "lp"))
grp  <- factor(ifelse(risk > m$cut_off, "High", "Low"), levels = c("Low", "High"))
fit  <- eBayes(lmFit(expr[, cli$sample], model.matrix(~ grp)))
tt   <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
tt$gene <- rownames(tt)
tt   <- tt[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]
tt   <- tt[order(tt$adj.P.Val, -abs(tt$logFC)), ]
write.csv(tt, "results/tables/TCGA_risk_DEG.csv", row.names = FALSE)
up   <- tt$gene[tt$adj.P.Val < 0.05 & tt$logFC > 0.5]
down <- tt$gene[tt$adj.P.Val < 0.05 & tt$logFC < -0.5]
say("TCGA 风险分组 DEG（FDR<0.05, |logFC|>0.5）：上调 ", length(up), "，下调 ", length(down))
say("Top up: ", paste(head(tt$gene[tt$logFC > 0], 8), collapse = ", "))

# ---------- 2. DGIdb GraphQL 查询 ----------
dgidb_gql <- function(query) {
  r <- POST("https://dgidb.org/api/graphql",
            body = toJSON(list(query = query), auto_unbox = TRUE),
            content_type_json(), timeout(60))
  stop_for_status(r)
  txt <- content(r, as = "text", encoding = "UTF-8")
  fromJSON(txt, simplifyVector = FALSE)
}
parse_gene_nodes <- function(res) {
  nodes <- res$data$genes$nodes
  if (length(nodes) == 0) return(data.frame())
  rows <- list()
  for (nd in nodes) {
    ints <- nd$interactions
    if (is.null(ints) || length(ints) == 0) next
    for (it in ints) {
      rows[[length(rows) + 1]] <- data.frame(
        gene = nd$name,
        drug = if (is.null(it$drug$name)) NA_character_ else it$drug$name,
        interactionScore = if (is.null(it$interactionScore)) NA_real_ else as.numeric(it$interactionScore),
        interactionType = paste(vapply(it$interactionTypes %||% list(), function(x) x$type %||% "", ""), collapse = ";"),
        sources = paste(vapply(it$sources %||% list(), function(x) x$sourceDbName %||% "", ""), collapse = ";"),
        stringsAsFactors = FALSE)
    }
  }
  if (length(rows) == 0) return(data.frame())
  do.call(rbind, rows)
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

core   <- read.csv("results/tables/core_genes.csv", stringsAsFactors = FALSE)$gene
cand   <- read.csv("results/tables/candidate_genes.csv", check.names = FALSE)$symbol
query_genes <- function(gl) {
  q <- paste0('{ genes(names: ', toJSON(gl), ') { nodes { name interactions { drug { name } interactionScore interactionTypes { type } sources { sourceDbName } } } } }')
  parse_gene_nodes(dgidb_gql(q))
}
gi_core <- tryCatch(query_genes(core), error = function(e) { say("DGIdb core 查询失败：", conditionMessage(e)); data.frame() })
gi_cand <- tryCatch(query_genes(unique(cand)), error = function(e) { say("DGIdb cand 查询失败：", conditionMessage(e)); data.frame() })
write.csv(gi_core, "results/tables/dgidb_core_interactions.csv", row.names = FALSE)
write.csv(gi_cand, "results/tables/dgidb_candidate_interactions.csv", row.names = FALSE)
say("DGIdb：7 核心基因互作 ", nrow(gi_core), " 条；41 候选基因互作 ", nrow(gi_cand), " 条")
if (nrow(gi_core) > 0) print(gi_core)

# 候选药：top 12 高风险更敏感 + top 12 高风险更耐药
dd <- read.csv("results/tables/drug_risk_diff.csv", check.names = FALSE)
dd$clean <- sub("_[0-9]+$", "", dd$drug)
dd <- dd[order(dd$delta), ]
pick <- unique(c(head(dd$clean, 12), tail(dd$clean, 12)))
pick <- toupper(pick)
say("查询 DGIdb 的候选药：", paste(pick, collapse = ", "))
drug_q <- paste0('{ drugs(names: ', toJSON(pick), ') { nodes { name interactions { gene { name } interactionScore interactionTypes { type } } } } }')
res_d <- tryCatch(dgidb_gql(drug_q), error = function(e) { say("DGIdb drug 查询失败：", conditionMessage(e)); NULL })
if (!is.null(res_d)) {
  rows <- list()
  for (nd in res_d$data$drugs$nodes) {
    if (length(nd$interactions) == 0) next
    for (it in nd$interactions) {
      rows[[length(rows) + 1]] <- data.frame(
        dgidb_drug = nd$name, target_gene = it$gene$name,
        interactionScore = if (is.null(it$interactionScore)) NA_real_ else as.numeric(it$interactionScore),
        interactionType = paste(vapply(it$interactionTypes %||% list(), function(x) x$type %||% "", ""), collapse = ";"),
        stringsAsFactors = FALSE)
    }
  }
  dt <- if (length(rows)) do.call(rbind, rows) else data.frame(dgidb_drug=character(), target_gene=character(), interactionScore=numeric(), interactionType=character())
} else dt <- data.frame(dgidb_drug=character(), target_gene=character(), interactionScore=numeric(), interactionType=character())
write.csv(dt, "results/tables/dgidb_predicted_drug_targets.csv", row.names = FALSE)
say("DGIdb：候选药靶点互作 ", nrow(dt), " 条，涉及药物 ", length(unique(dt$dgidb_drug)), " 个")

# ---------- 3. Enrichr 药物靶点富集 ----------
LISTS <- list(
  risk_up = up,
  risk_down = down,
  candidate_41 = cand,
  core_7 = core
)
LIB <- c("DGIdb_Drug_Targets_2024", "DSigDB")
# --- Enrichr 调用：curl + HTTP/1.1 + 重试（避免 HTTP2 framing/超时导致整表丢失） ---
.enrichr_retry <- function(fun, n = 4, wait = 10) {
  last <- NULL
  for (i in seq_len(n)) {
    z <- tryCatch(fun(), error = function(e) { last <<- e; NULL })
    if (!is.null(z)) return(z)
    Sys.sleep(wait * i)
  }
  stop(if (!is.null(last)) conditionMessage(last) else "Enrichr retry failed")
}
enrichr_add <- function(genes, desc) {
  .enrichr_retry(function() {
    h <- curl::new_handle(timeout = 300, http_version = 1)
    h <- curl::handle_setform(h, list = paste(genes, collapse = "\n"), description = desc)
    r <- curl::curl_fetch_memory("https://maayanlab.cloud/Enrichr/addList", handle = h)
    if (r$status_code >= 300) stop("HTTP ", r$status_code)
    jsonlite::fromJSON(rawToChar(r$content), simplifyVector = FALSE)
  })
}
enrichr_get <- function(uid, lib) {
  .enrichr_retry(function() {
    Sys.sleep(2)
    h <- curl::new_handle(timeout = 600, http_version = 1)
    r <- curl::curl_fetch_memory(sprintf("https://maayanlab.cloud/Enrichr/enrich?userListId=%s&backgroundType=%s", uid, lib), handle = h)
    if (r$status_code >= 300) stop("HTTP ", r$status_code)
    d <- jsonlite::fromJSON(rawToChar(r$content), simplifyVector = FALSE)
    v <- d[[lib]]
    if (is.null(v) || length(v) == 0) stop("empty result for ", lib)
    v
  })
}
all_enr <- list()
for (nm in names(LISTS)) {
  genes <- unique(na.omit(LISTS[[nm]]))
  if (length(genes) == 0) next
  say("Enrichr 提交 ", nm, "：", length(genes), " 个基因")
  add <- tryCatch(enrichr_add(genes, paste0("glioma_ferroptosis_", nm)), error = function(e) { say("addList 失败：", conditionMessage(e)); NULL })
  if (is.null(add)) next
  uid <- add$userListId
  for (lib in LIB) {
    rows <- tryCatch(enrichr_get(uid, lib), error = function(e) { say("enrich 失败 ", nm, "/", lib, "：", conditionMessage(e)); NULL })
    if (is.null(rows) || length(rows) == 0) next
    df <- do.call(rbind, lapply(rows, function(x) data.frame(
      rank = as.integer(x[[1]]), term = as.character(x[[2]]),
      p = as.numeric(x[[3]]), z = as.numeric(x[[4]]), combined = as.numeric(x[[5]]),
      genes = paste(unlist(x[[6]]), collapse = ";"), stringsAsFactors = FALSE)))
    df$list <- nm; df$library <- lib
    df$q_bh <- p.adjust(df$p, method = "BH")
    all_enr[[length(all_enr) + 1]] <- df
    say("  ", lib, "：", nrow(df), " 个 term；top1 = ", df$term[1], " (p=", signif(df$p[1], 3), ", combined=", round(df$combined[1], 1), ")")
  }
}
enr <- if (length(all_enr)) do.call(rbind, all_enr) else data.frame()
# 若本次有 list×library 缺失（接口失败），保留上一次的对应结果，避免覆盖造成数据丢失
old_file <- "results/tables/enrichr_drugtargets.csv"
if (file.exists(old_file) && nrow(enr) > 0) {
  old_enr <- tryCatch(read.csv(old_file, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(old_enr) && nrow(old_enr) > 0) {
    have <- paste(enr$list, enr$library)
    keep <- !(paste(old_enr$list, old_enr$library) %in% have)
    if (any(keep)) {
      say("Enrichr 本次缺失组合，保留旧结果 ", sum(keep), " 行（", length(unique(paste(old_enr$list[keep], old_enr$library[keep]))), " 组）")
      enr <- rbind(enr, old_enr[keep, names(enr), drop = FALSE])
    }
  }
}
write.csv(enr, "results/tables/enrichr_drugtargets.csv", row.names = FALSE)

# top 表（每个 list × library 取 top 15）
if (nrow(enr) > 0) {
  top <- do.call(rbind, lapply(split(enr, list(enr$list, enr$library), drop = TRUE), function(x) head(x[order(x$p), ], 15)))
  write.csv(top, "results/tables/enrichr_drugtargets_top.csv", row.names = FALSE)
  p1 <- ggplot(top[top$list == "risk_up", ],
               aes(x = combined, y = reorder(paste0(term, " [", library, "]"), combined), fill = library)) +
    geom_col() + facet_wrap(~ list, scales = "free_y") +
    labs(x = "Enrichr combined score", y = NULL,
         title = "Drug-target enrichment of genes up-regulated in high-risk TCGA gliomas") +
    theme_bw(base_size = 10) + theme(axis.text.y = element_text(size = 7))
  ggsave("results/figures/Drug_target_enrichment_risk_up.png", p1, width = 9, height = 7, dpi = 300)
  p2 <- ggplot(top[top$list == "candidate_41", ],
               aes(x = combined, y = reorder(paste0(term, " [", library, "]"), combined), fill = library)) +
    geom_col() + labs(x = "Enrichr combined score", y = NULL,
                      title = "Drug-target enrichment of the 41 candidate genes") +
    theme_bw(base_size = 10) + theme(axis.text.y = element_text(size = 7))
  ggsave("results/figures/Drug_target_enrichment_candidates.png", p2, width = 9, height = 6, dpi = 300)
}

# ---------- 4. 候选药靶点与高/低风险表达方向 ----------
if (nrow(dt) > 0) {
  dd2 <- read.csv("results/tables/drug_risk_diff.csv", check.names = FALSE)
  dd2$clean <- toupper(sub("_[0-9]+$", "", dd2$drug))
  dt2 <- merge(dt, unique(dd2[, c("clean", "delta", "P_adj")]), by.x = "dgidb_drug", by.y = "clean", all.x = TRUE)
  dt2$in_deg <- dt2$target_gene %in% tt$gene
  fe <- match(dt2$target_gene, tt$gene)
  dt2$logFC_high_vs_low <- tt$logFC[fe]
  dt2$adjP <- tt$adj.P.Val[fe]
  dt2$direction <- ifelse(dt2$delta < 0, "More sensitive in high-risk", "More resistant in high-risk")
  write.csv(dt2, "results/tables/drug_target_risk_alignment_targets.csv", row.names = FALSE)
  align <- do.call(rbind, lapply(split(dt2, dt2$dgidb_drug), function(x) {
    x <- x[!is.na(x$logFC_high_vs_low), ]
    if (nrow(x) == 0) return(NULL)
    data.frame(drug = x$dgidb_drug[1], delta = x$delta[1], direction = x$direction[1],
               n_targets = nrow(x), n_up = sum(x$logFC_high_vs_low > 0),
               median_logFC = median(x$logFC_high_vs_low),
               mean_logFC = mean(x$logFC_high_vs_low),
               frac_up = mean(x$logFC_high_vs_low > 0),
               # Fisher：该药靶点中高风险上调（logFC>0）比例 vs 其余基因
               fisher_p = fisher.test(matrix(c(sum(x$logFC_high_vs_low > 0), sum(x$logFC_high_vs_low <= 0),
                                                sum(tt$logFC > 0), sum(tt$logFC <= 0)), nrow = 2))$p.value,
               stringsAsFactors = FALSE)
  }))
  if (!is.null(align)) {
    align <- align[order(-align$frac_up), ]
    write.csv(align, "results/tables/drug_target_risk_alignment.csv", row.names = FALSE)
    say("候选药靶点风险方向：")
    print(head(align, 12))
    p3 <- ggplot(align, aes(x = median_logFC, y = reorder(drug, median_logFC), fill = direction)) +
      geom_col() + geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
      labs(x = "Median log2FC of drug targets (High vs Low risk)", y = NULL, fill = NULL,
           title = "Predicted drug targets: expression direction in high-risk TCGA gliomas") +
      theme_bw(base_size = 10) + theme(legend.position = "bottom")
    ggsave("results/figures/Drug_target_risk_alignment.png", p3, width = 8.5, height = 7, dpi = 300)
  }
}

say("完成：见 results/tables/TCGA_risk_DEG.csv、dgidb_*.csv、enrichr_drugtargets*.csv、drug_target_risk_alignment*.csv 与 results/figures/Drug_target_*.png")
