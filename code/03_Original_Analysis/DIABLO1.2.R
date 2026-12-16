# ==============================================================================
# v6.0 皮层多组学流水线 [方案 B: 30/30 全景网络] 
# (输入特征: 5000 RNA, 15000 ATAC - 样本显式对齐修复版)
# ==============================================================================

suppressMessages({
  library(DiffBind); library(DESeq2); library(mixOmics); library(dplyr)
  library(tibble); library(matrixStats); library(ChIPseeker); library(GenomicFeatures)
  library(GenomicRanges); library(rtracklayer); library(stringr); library(clusterProfiler)
})

message("🚀 启动 v6.0 方案 B (30/30 全景网络) 流水线...")

# ==========================================
# 1. 数据清洗与矩阵提取 (显式指定 16 个样本，防止维度报错)
# ==========================================
dba_obj <- readRDS("Cortex_Counted_DBA.rds")
atac_raw_df <- dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
rownames(atac_raw_df) <- paste(atac_raw_df$CHR, atac_raw_df$START, atac_raw_df$END, sep = "_")
colnames(atac_raw_df) <- gsub("ALC", "CAL", colnames(atac_raw_df))
colnames(atac_raw_df) <- gsub("IFC", "CIF", colnames(atac_raw_df))

atac_counts <- atac_raw_df %>% 
  dplyr::select(CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>% 
  as.matrix() %>% round()

# 【请在此处填入真实的 RNA 总表文件名】
rna_raw_df <- read.delim("gene_count.xls", stringsAsFactors = FALSE)
rna_counts <- rna_raw_df %>% 
  dplyr::select(gene_name, 
                CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>%
  filter(!is.na(gene_name) & gene_name != "") %>% 
  arrange(desc(rowSums(across(where(is.numeric))))) %>%
  distinct(gene_name, .keep_all = TRUE) %>% 
  column_to_rownames("gene_name") %>% as.matrix()

# 强制验证样本对齐状态
if(!identical(colnames(rna_counts), colnames(atac_counts))) stop("🚨 样本列名仍不匹配！")

# ==========================================
# 2. VST 转换与特征过滤 (锁定 5000 / 15000)
# ==========================================
coldata <- data.frame(Group = factor(ifelse(grepl("CAL", colnames(rna_counts)), "CAL", "CIF"), levels = c("CAL", "CIF")))
rownames(coldata) <- colnames(rna_counts)

dds_rna <- DESeqDataSetFromMatrix(countData = rna_counts, colData = coldata, design = ~ Group)
dds_rna <- dds_rna[rowSums(counts(dds_rna) >= 5) >= 8, ]
vst_rna_top <- assay(vst(dds_rna, blind = FALSE))[names(sort(rowVars(assay(vst(dds_rna, blind = FALSE))), decreasing = TRUE))[1:5000], ]

dds_atac <- DESeqDataSetFromMatrix(countData = atac_counts, colData = coldata, design = ~ Group)
dds_atac <- dds_atac[rowSums(counts(dds_atac) >= 5) >= 8, ]
vst_atac_top <- assay(vst(dds_atac, blind = FALSE))[names(sort(rowVars(assay(vst(dds_atac, blind = FALSE))), decreasing = TRUE))[1:15000], ]

X <- list(RNA = t(vst_rna_top), ATAC = t(vst_atac_top))
Y <- coldata$Group
design <- matrix(0.1, ncol = 2, nrow = 2, dimnames = list(names(X), names(X))); diag(design) <- 0 

# ==========================================
# 3. 提取 30/30 核心特征并运行临时模型抓取 Peak
# ==========================================
keepX_optimal <- list(RNA = c(30, 30), ATAC = c(30, 30))
temp.diablo <- block.splsda(X = X, Y = Y, ncomp = 2, keepX = keepX_optimal, design = design)
selected_ATAC <- selectVar(temp.diablo, comp = 1)$ATAC$name

# ==========================================
# 4. 本地 GTF 智能注释与元件后缀命名
# ==========================================
custom_gtf_path <- "/Users/fanyibo/Desktop/3.31_ALL RE/raw__dba/gene.gtf"
txdb_custom <- makeTxDbFromGFF(custom_gtf_path, format = "gtf")
peak_split <- str_split_fixed(selected_ATAC, "_", 3); raw_chr <- peak_split[, 1]
final_chr <- if(any(grepl("chr", seqlevels(txdb_custom)))) { ifelse(grepl("^chr", raw_chr), raw_chr, paste0("chr", raw_chr)) } else { gsub("^chr", "", raw_chr) }

peak_gr <- makeGRangesFromDataFrame(data.frame(chr = final_chr, start = as.numeric(peak_split[, 2]), end = as.numeric(peak_split[, 3]), Peak_ID = selected_ATAC), keep.extra.columns = TRUE)
anno_df <- as.data.frame(annotatePeak(peak_gr, tssRegion = c(-3000, 3000), TxDb = txdb_custom))

gene_map <- as.data.frame(rtracklayer::import(custom_gtf_path)) %>% filter(type == "gene") %>% dplyr::select(gene_id, gene_name) %>% distinct(gene_id, .keep_all = TRUE)
anno_df_final <- anno_df %>% left_join(gene_map, by = c("geneId" = "gene_id"))

# 智能生成生物学元件后缀 (如: Sirt1_Distal, Bdnf_Intron)
matched_genes <- anno_df_final$gene_name[match(selected_ATAC, anno_df_final$Peak_ID)]
matched_genes[is.na(matched_genes) | matched_genes == ""] <- "Reg"
element_type <- case_when(
  grepl("Promoter", anno_df_final$annotation[match(selected_ATAC, anno_df_final$Peak_ID)], ignore.case = T) ~ "Promoter", 
  grepl("Distal", anno_df_final$annotation[match(selected_ATAC, anno_df_final$Peak_ID)], ignore.case = T) ~ "Distal", 
  grepl("Intron", anno_df_final$annotation[match(selected_ATAC, anno_df_final$Peak_ID)], ignore.case = T) ~ "Intron", 
  grepl("Exon", anno_df_final$annotation[match(selected_ATAC, anno_df_final$Peak_ID)], ignore.case = T) ~ "Exon", 
  TRUE ~ "Reg"
)
pretty_atac_names <- make.unique(paste0(matched_genes, "_", element_type))

# ==========================================
# 5. 重置 X 矩阵、替换列名并构建最终模型
# ==========================================
X <- list(RNA = t(vst_rna_top), ATAC = t(vst_atac_top)) # 防止命名污染
colnames(X$ATAC)[match(selected_ATAC, colnames(X$ATAC))] <- pretty_atac_names
final.diablo <- block.splsda(X = X, Y = Y, ncomp = 2, keepX = keepX_optimal, design = design)

# ==========================================
# 6. 绘图与导出 (针对 30/30 皮层优化的缩小字体版)
# ==========================================
pdf("DIABLO_30_30_Cortex.pdf", width = 10, height = 10)
plotIndiv(final.diablo, ind.names = FALSE, legend = TRUE, title = 'DIABLO: Sample Clustering', ellipse = TRUE, style = "ggplot2", col.per.group = c("#313695", "#E31A1C"))
plotDiablo(final.diablo, ncomp = 1, col.per.group = c("#313695", "#E31A1C"))

par(pty = "s")
circosPlot(final.diablo, cutoff = 0.7, line = TRUE, 
           color.blocks = c("#1b9e77", "#d95f02"), 
           color.cor = c("#E31A1C", "#313695"), 
           size.labels = 0.4,   # 专属 Cortex 缩小字号，防止 30 个特征互相重叠
           size.variables = 0.4) 
dev.off()

write.csv(anno_df_final, "DIABLO_30_30_ATAC_Annotated.csv", row.names = FALSE)
write.csv(selectVar(final.diablo, comp = 1)$RNA$value, "DIABLO_30_30_RNA_Weights.csv")
write.csv(selectVar(final.diablo, comp = 1)$ATAC$value, "DIABLO_30_30_ATAC_Weights.csv")

# ==========================================
# 7. 下游富集分析除杂模块 (剔除小鼠 HPV 干扰)
# ==========================================
clean_kegg_results <- function(kegg_results_obj) {
  as.data.frame(kegg_results_obj) %>% filter(Description != "Human papillomavirus infection - Mus musculus (house mouse)")
}

message("🎉 30/30 全景网络版流水线全线运行成功！")