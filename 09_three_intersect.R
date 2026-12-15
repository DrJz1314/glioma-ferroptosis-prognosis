# ============================================================
# 09_three_intersect.R
# 用途：确定候选基因（方案 M4）
#   主候选池 = 稳健 DEG ∩ FerrDb（铁死亡相关且差异稳健）→ 交给 M5 的四种算法筛选
#   核心候选 = 上面再 ∩ WGCNA hub（差异 + 铁死亡 + 网络核心，三重证据）
# 前置：results/tables/high_confidence_DEG.csv、robust_DEG.csv、
#       WGCNA_hub_genes.csv、WGCNA_module_genes.csv、data/metadata/ferrdb_gene_set.csv
# 产物：results/tables/candidate_genes.csv（主候选，41 个量级）
#       results/tables/core_candidates.csv（核心候选，个位数）
#       results/figures/three_intersect_venn.png
# ============================================================

suppressPackageStartupMessages({ library(VennDiagram); library(grid) })
say <- function(...) cat(paste0(...), "\n")

# WGCNA 的 symbol 里会有 "A /// B" 复合符号，必须先拆开，否则交集必漏
clean_sym <- function(x) {
  x <- sub("\\s*///.*$", "", as.character(x))
  x <- trimws(x)
  x[!is.na(x) & x != "" & x != "---"]
}

# ---------- 1. 四份名单 ----------
deg  <- read.csv("results/tables/high_confidence_DEG.csv", stringsAsFactors = FALSE)
rob  <- read.csv("results/tables/robust_DEG.csv", stringsAsFactors = FALSE)
hub  <- read.csv("results/tables/WGCNA_hub_genes.csv", stringsAsFactors = FALSE)
hubg <- read.csv("results/tables/WGCNA_module_genes.csv", stringsAsFactors = FALSE)
ferr <- read.csv("data/metadata/ferrdb_gene_set.csv", stringsAsFactors = FALSE)

deg$sym  <- clean_sym(deg$symbol)
rob$sym  <- clean_sym(rob$symbol)
hub$sym  <- clean_sym(hub$gene)
hubg$sym <- clean_sym(hubg$gene)
ferr$sym <- clean_sym(ferr$Symbol)

deg_s <- unique(deg$sym); rob_s <- unique(rob$sym)
hub_s <- unique(hub$sym); ferr_s <- unique(ferr$sym)
say("三队列稳健 DEG：", length(deg_s), "；稳健 DEG（两队列）：", length(rob_s))
say("WGCNA hub：", length(hub_s), "；FerrDb：", length(ferr_s))

# ---------- 2. 主候选池 = DEG ∩ FerrDb ----------
cand <- sort(intersect(deg_s, ferr_s))
say("主候选池（DEG ∩ FerrDb）：", length(cand))

# ---------- 3. 核心候选 = 再加 WGCNA hub ----------
core <- sort(intersect(cand, hub_s))
say("核心候选（DEG ∩ FerrDb ∩ hub）：", length(core), " → ", paste(core, collapse = ", "))

# ---------- 4. 注释表 ----------
hub_d  <- hub[!duplicated(hub$sym), ]
hubg_d <- hubg[!duplicated(hubg$sym), ]
ferr_d <- ferr[!duplicated(ferr$sym), ]

cand_df <- data.frame(
  symbol         = cand,
  logFC_chip     = deg$logFC_chip[match(cand, deg$sym)],
  logFC_50161    = deg$logFC_50161[match(cand, deg$sym)],
  module         = hubg_d$module[match(cand, hubg_d$sym)],
  kME            = hub_d$kME[match(cand, hub_d$sym)],
  GS_grade       = hub_d$GS_grade[match(cand, hub_d$sym)],
  GS_ferroptosis = hub_d$GS_ferroptosis[match(cand, hub_d$sym)],
  ferrdb_role    = ferr_d$Role[match(cand, ferr_d$sym)],
  is_core        = cand %in% core,
  stringsAsFactors = FALSE
)
cand_df <- cand_df[order(-cand_df$is_core, -abs(cand_df$logFC_chip)), ]
write.csv(cand_df, "results/tables/candidate_genes.csv", row.names = FALSE)
print(head(cand_df, 20))

core_df <- cand_df[cand_df$is_core, ]
write.csv(core_df, "results/tables/core_candidates.csv", row.names = FALSE)

# ---------- 5. 三 Venn ----------
n12 <- length(intersect(deg_s, hub_s))
n13 <- length(intersect(deg_s, ferr_s))
n23 <- length(intersect(hub_s, ferr_s))
png("results/figures/three_intersect_venn.png", width = 1700, height = 1500, res = 150)
grid.newpage()
draw.triple.venn(
  area1 = length(deg_s), area2 = length(hub_s), area3 = length(ferr_s),
  n12 = n12, n13 = n13, n23 = n23, n123 = length(core),
  category = c(paste0("High-confidence DEG\n(", length(deg_s), ")"),
               paste0("WGCNA hub\n(", length(hub_s), ")"),
               paste0("FerrDb\n(", length(ferr_s), ")")),
  fill = c("#2E86C1", "#C0392B", "#27AE60"), alpha = c(0.45, 0.45, 0.45),
  lty = "blank", cex = 1.1, cat.cex = 1.0, cat.pos = c(-30, 30, 180),
  cat.dist = c(0.05, 0.05, 0.06), scaled = FALSE, euler.d = FALSE
)
grid.text(paste0("Core candidates (3-way): ", length(core),
                  "   |   DEG-ferroptosis candidates: ", length(cand)),
          x = 0.5, y = 0.97, gp = gpar(cex = 1.0, fontface = "bold"))
dev.off()

# ---------- 6. 打印主候选全表，便于肉眼过一遍 ----------
say(""); say("主候选池全部 ", length(cand), " 个：")
print(cand_df[, c("symbol", "logFC_chip", "logFC_50161", "module", "ferrdb_role")], row.names = FALSE)

say("")
say("---- 验收 ----")
say("1) 主候选池应落在 20–300（本方案 M4 的规模区间），本结果 ", length(cand), " 个；")
say("2) 核心候选是“差异 + 网络核心 + 铁死亡”三重证据，通常 3–20 个，本结果 ", length(core), " 个；")
say("3) 候选里若出现 SLC7A11/GPX4/ACSL4/TFRC/STEAP3 等已知基因，说明方向正确。")
say("下一步：Rscript scripts/10_ml_screen.R（对主候选池做四算法 + bootstrap 稳定性筛选）")
