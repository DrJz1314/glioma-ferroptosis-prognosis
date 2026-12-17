suppressPackageStartupMessages({library(DESeq2); library(org.Hs.eg.db); library(AnnotationDbi); library(ggplot2)})
dir.create("results/tables",showWarnings=FALSE,recursive=TRUE); dir.create("results/figures",showWarnings=FALSE,recursive=TRUE)
# ---- GSE236253: U87, Erastin 10uM 72h vs control, bulk RNA-seq (n=2 each) ----
cnt <- read.delim(gzfile("data/raw/perturb2/GSE236253_U87.count.txt.gz"), skip=1, check.names=FALSE)
cat("dim",dim(cnt),"\n"); print(colnames(cnt)[7:10])
counts <- cnt[,c(1,7:10)]
counts$Geneid <- sub("\\..*$","",counts$Geneid)
colnames(counts) <- c("Geneid","Control_1","Control_2","Erastin_1","Erastin_2")
for (cc in 2:5) counts[[cc]] <- as.integer(round(as.numeric(counts[[cc]])))
sym <- mapIds(org.Hs.eg.db, keys=unique(counts$Geneid), column="SYMBOL", keytype="ENSEMBL", multiVals="first")
counts$symbol <- unname(sym[counts$Geneid])
cat("unmapped:",sum(is.na(counts$symbol)),"of",nrow(counts),"\n")
counts <- counts[!is.na(counts$symbol) & counts$symbol!="",]
mat <- rowsum(as.matrix(counts[,2:5]), group=counts$symbol, reorder=TRUE)
meta <- data.frame(row.names=c("Control_1","Control_2","Erastin_1","Erastin_2"),
                   group=factor(c("Control","Control","Erastin","Erastin"), levels=c("Control","Erastin")))
keep <- rowSums(mat) >= 10
dds <- DESeqDataSetFromMatrix(countData=mat[keep,], colData=meta, design=~group)
dds <- DESeq(dds, quiet=TRUE)
res <- results(dds, contrast=c("group","Erastin","Control"))
rdf <- data.frame(symbol=rownames(res), baseMean=res$baseMean, log2FC=res$log2FoldChange, lfcSE=res$lfcSE, stat=res$stat, P=res$pvalue, FDR=res$padj, stringsAsFactors=FALSE)
rdf <- rdf[order(rdf$P),]
write.csv(rdf, "results/tables/GSE236253_U87_erastin_DESeq2.csv", row.names=FALSE)
core <- c("KIF20A","TIMP1","CAPG","HOTAIR","STEAP3","GALNT14","GLS2")
cg <- rdf[rdf$symbol %in% core,]; cg$in_model <- cg$symbol %in% c("KIF20A","TIMP1","CAPG","HOTAIR","GALNT14","GLS2")
cat("\nCore genes in GSE236253:\n"); print(cg, row.names=FALSE)
write.csv(cg,"results/tables/GSE236253_U87_erastin_core_genes.csv",row.names=FALSE)
markers <- c("SLC7A11","GPX4","ACSL4","FTH1","HMOX1","SLC40A1","FTL","TFRC","NQO1","CHAC1","NFE2L2")
mg <- rdf[rdf$symbol %in% markers,]
write.csv(mg,"results/tables/GSE236253_U87_erastin_ferroptosis_markers.csv",row.names=FALSE)
cat("\nFerroptosis markers:\n"); print(mg, row.names=FALSE)
cat("\nDEG summary (FDR<0.05 & |log2FC|>1):", sum(!is.na(rdf$FDR)&rdf$FDR<0.05&abs(rdf$log2FC)>1),"\n")
# figures
p <- ggplot(cg, aes(x=log2FC, y=reorder(symbol,log2FC), fill=log2FC>0)) + geom_col(width=0.65) + geom_vline(xintercept=0,linetype=2) + scale_fill_manual(values=c("TRUE"="#C0392B","FALSE"="#2E86C1")) + theme_bw(base_size=10) + theme(legend.position="none") + labs(x="log2 fold change (Erastin vs control)", y=NULL, title="GSE236253 U87: core genes after Erastin 10 µM 72 h")
ggsave("results/figures/GSE236253_core_genes_logFC.pdf", p, width=5.6, height=4.2)
ggsave("results/figures/GSE236253_core_genes_logFC.png", p, width=5.6, height=4.2, dpi=200)
# volcano quick
rdf$neglogP <- -log10(rdf$P); rdf$class <- ifelse(!is.na(rdf$FDR)&rdf$FDR<0.05&rdf$log2FC>1,"Up",ifelse(!is.na(rdf$FDR)&rdf$FDR<0.05&rdf$log2FC< -1,"Down","NS"))
pv <- ggplot(rdf[is.finite(rdf$neglogP),], aes(x=log2FC,y=neglogP,color=class)) + geom_point(size=0.7,alpha=0.6) + scale_color_manual(values=c("Up"="#C0392B","Down"="#2E86C1","NS"="grey75")) + theme_bw(base_size=10) + geom_vline(xintercept=c(-1,1),linetype=2) + labs(x="log2 fold change", y="-log10(P)", title="GSE236253 U87 Erastin vs control")
ggsave("results/figures/GSE236253_volcano.pdf", pv, width=5.6, height=4.2)
ggsave("results/figures/GSE236253_volcano.png", pv, width=5.6, height=4.2, dpi=200)
