suppressPackageStartupMessages({library(pheatmap); library(dplyr); library(tidyr)})
out <- "/Users/fanyibo/Desktop/A&D round 3 (15 Dec 2026)/03_Working/fig2e"
k <- read.csv("/Users/fanyibo/Desktop/publications /Ageing & Disease/3.31_ALL RE/Pvalue set/Enrichment_Tables/Cortex_Pval_TOTAL_KEGG.csv", stringsAsFactors=FALSE)
e <- read.csv("/Users/fanyibo/Desktop/publications /Ageing & Disease/3.31_ALL RE/Pvalue set/ATAC_Cortex_Counts_with_Gene.csv", stringsAsFactors=FALSE, check.names=FALSE)
prom <- read.csv("/Users/fanyibo/Desktop/publications /Ageing & Disease/old files a&d/A&D revision/mixomics/Cortex_DARs_PROMOTER_ONLY_Fixed.csv", stringsAsFactors=FALSE)
pw <- k %>% filter(Description=="Pathways of neurodegeneration - multiple diseases") %>% select(geneID) %>%
  separate_rows(geneID, sep="[/,]") %>% mutate(S=toupper(trimws(geneID))) %>% distinct(S) %>% pull(S)
prom$S <- toupper(trimws(prom$Gene)); sub <- prom %>% filter(S %in% pw)
e$id <- paste(e$Chr, e$Start, e$End, sep="_"); sub$id <- paste(sub$seqnames, sub$start, sub$end, sep="_")
mm <- e %>% filter(id %in% sub$id)
mm <- mm[match(sub$id, mm$id),]
rownames(mm) <- make.unique(sub$S)
M <- as.matrix(mm[, c(paste0("ALC",1:8), paste0("IFC",9:16))])
colnames(M) <- c(paste0("AL",1:8), paste0("IF",9:16))
cat("rows(peaks):", nrow(M), "| unique genes:", length(unique(sub$S)), "\n")
pheatmap(M, scale="row", color=colorRampPalette(c("#4575b4","white","#d73027"))(100),
         breaks=seq(-3,3,length.out=101), cluster_cols=FALSE, cluster_rows=TRUE,
         show_rownames=TRUE, fontsize_row=7, fontsize_col=9, border_color=NA,
         main="Pathways of neurodegeneration – multiple diseases",
         filename=file.path(out, "Fig2e_resized_labels7.pdf"), width=6, height=16)
cat("saved\n")
