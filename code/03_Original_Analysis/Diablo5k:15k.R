# ==============================================================================
# v6.0 皮层多组学流水线 [终极发文版: 30/30 全景网络 + 样本级热图 + 相关性散点图] 
# (输入特征: 5000 RNA, 15000 ATAC - 样本显式对齐修复版)
# ==============================================================================

suppressMessages({
  library(DiffBind); library(DESeq2); library(mixOmics); library(dplyr)
  library(tibble); library(matrixStats); library(ChIPseeker); library(GenomicFeatures)
  library(GenomicRanges); library(rtracklayer); library(stringr); library(clusterProfiler)
  library(ggplot2); library(pheatmap)
})

message("🚀 启动 v6.0 终极发文版流水线...")

# ==========================================
# 1. 数据清洗与矩阵提取 (显式指定 16 个样本)
# ==========================================
# 读取 ATAC 数据
dba_obj <- readRDS("Cortex_Counted_DBA.rds")
atac_raw_df <- dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
rownames(atac_raw_df) <- paste(atac_raw_df$CHR, atac_raw_df$START, atac_raw_df$END, sep = "_")
colnames(atac_raw_df) <- gsub("ALC", "CAL", colnames(atac_raw_df))
colnames(atac_raw_df) <- gsub("IFC", "CIF", colnames(atac_raw_df))

atac_counts <- atac_raw_df %>% 
  dplyr::select(CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>% 
  as.matrix() %>% round()

# 读取 RNA 数据【请确保文件名正确】
rna_raw_df <- read.delim("", stringsAsFactors = FALSE)
rna_counts <- rna_raw_df %>% 
  dplyr::select(gene_name, 
                CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>%
  filter(!is.na(gene_name) & gene_name != "") %>% 
  arrange(desc(rowSums(across(where(is.numeric))))) %>%
  distinct(gene_name, .keep_all = TRUE) %>% 
  column_to_rownames("gene_name") %>% as.matrix()

if(!identical(colnames(rna_counts), colnames(atac_counts))) stop("🚨 样本列名仍不匹配！")

# ==========================================
# 2. VST 标准化与全量矩阵生成
# ==========================================
coldata <- data.frame(Group = factor(ifelse(grepl("CAL", colnames(rna_counts)), "CAL", "CIF"), levels = c("CAL", "CIF")))
rownames(coldata) <- colnames(rna_counts)

# RNA 预处理
dds_rna <- DESeqDataSetFromMatrix(countData = rna_counts, colData = coldata, design = ~ Group)
dds_rna <- dds_rna[rowSums(counts(dds_rna) >= 5) >= 8, ]
vst_rna_top <- assay(vst(dds_rna, blind = FALSE))[names(sort(rowVars(assay(vst(dds_rna, blind = FALSE))), decreasing = TRUE))[1:5000], ]

# ATAC 预处理 (提取两个矩阵：一个用于热图，一个用于模型)
dds_atac <- DESeqDataSetFromMatrix(countData = atac_counts, colData = coldata, design = ~ Group)
dds_atac <- dds_atac[rowSums(counts(dds_atac) >= 5) >= 8, ]
vst_atac_matrix <- assay(vst(dds_atac, blind = FALSE)) # 保留全量 VST 矩阵用于画热图
vst_atac_top <- vst_atac_matrix[names(sort(rowVars(vst_atac_matrix), decreasing = TRUE))[1:15000], ]

X <- list(RNA = t(vst_rna_top), ATAC = t(vst_atac_top))
Y <- coldata$Group
design <- matrix(0.1, ncol = 2, nrow = 2, dimnames = list(names(X), names(X))); diag(design) <- 0 

# ==========================================
# 3. 提取 30/30 核心特征并运行临时模型
# ==========================================
keepX_optimal <- list(RNA = c(30, 30), ATAC = c(30, 30))
temp.diablo <- block.splsda(X = X, Y = Y, ncomp = 2, keepX = keepX_optimal, design = design)
selected_ATAC <- selectVar(temp.diablo, comp = 1)$ATAC$name

# ==========================================
# 4. 智能注释与元件后缀命名 (Distal, Intron等)
# ==========================================
custom_gtf_path <- "/Users/fanyibo/Desktop/3.31_ALL RE/raw__dba/gene.gtf"
txdb_custom <- makeTxDbFromGFF(custom_gtf_path, format = "gtf")
peak_split <- str_split_fixed(selected_ATAC, "_", 3); raw_chr <- peak_split[, 1]
final_chr <- if(any(grepl("chr", seqlevels(txdb_custom)))) { ifelse(grepl("^chr", raw_chr), raw_chr, paste0("chr", raw_chr)) } else { gsub("^chr", "", raw_chr) }

peak_gr <- makeGRangesFromDataFrame(data.frame(chr = final_chr, start = as.numeric(peak_split[, 2]), end = as.numeric(peak_split[, 3]), Peak_ID = selected_ATAC), keep.extra.columns = TRUE)
anno_df <- as.data.frame(annotatePeak(peak_gr, tssRegion = c(-3000, 3000), TxDb = txdb_custom))

gene_map <- as.data.frame(rtracklayer::import(custom_gtf_path)) %>% filter(type == "gene") %>% dplyr::select(gene_id, gene_name) %>% distinct(gene_id, .keep_all = TRUE)
anno_df_final <- anno_df %>% left_join(gene_map, by = c("geneId" = "gene_id"))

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
# 5. 构建最终 DIABLO 模型
# ==========================================
X <- list(RNA = t(vst_rna_top), ATAC = t(vst_atac_top))
colnames(X$ATAC)[match(selected_ATAC, colnames(X$ATAC))] <- pretty_atac_names
final.diablo <- block.splsda(X = X, Y = Y, ncomp = 2, keepX = keepX_optimal, design = design)

# ==========================================
# 6. 核心绘图 1：DIABLO 聚类与 Circos 圈图
# ==========================================
pdf("DIABLO_30_30_Cortex_StandardPlots_new.pdf", width = 10, height = 10)
plotIndiv(final.diablo, ind.names = FALSE, legend = TRUE, title = 'DIABLO: Sample Clustering', ellipse = TRUE, style = "ggplot2", col.per.group = c("#313695", "#E31A1C"))
par(pty = "s")
circosPlot(final.diablo, cutoff = 0.7, line = TRUE, 
           color.blocks = c("#1b9e77", "#d95f02"), color.cor = c("#E31A1C", "#313695"), 
           size.labels = 0.4, size.variables = 0.4) 
dev.off()

# ==========================================
# 7. 核心绘图 2：带有 R/P 值的全局相关性散点图
# ==========================================
plot_data <- data.frame(
  RNA_Variate = final.diablo$variates$RNA[, 1],
  ATAC_Variate = final.diablo$variates$ATAC[, 1],
  Group = final.diablo$Y
)
cor_stats <- cor.test(plot_data$RNA_Variate, plot_data$ATAC_Variate, method = "pearson")
r_text <- paste0("R = ", round(cor_stats$estimate, 3))
p_text <- ifelse(cor_stats$p.value < 0.001, "P < 0.001", paste0("P = ", signif(cor_stats$p.value, 3)))
annotation_text <- paste(r_text, p_text, sep = "\n")

p_diablo_cor <- ggplot(plot_data, aes(x = RNA_Variate, y = ATAC_Variate)) +
  geom_point(aes(fill = Group), shape = 21, size = 4, color = "black", stroke = 0.5) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE, alpha = 0.2) +
  scale_fill_manual(values = c("CAL" = "#313695", "CIF" = "#E31A1C")) +
  theme_classic() +
  labs(title = "Multi-omics Global Integration", x = "RNA Latent Component 1", y = "ATAC Latent Component 1") +
  annotate("text", x = min(plot_data$RNA_Variate) * 0.9, y = max(plot_data$ATAC_Variate) * 0.9, 
           label = annotation_text, hjust = 0, vjust = 1, size = 5, fontface = "bold.italic") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text = element_text(size = 12, color = "black"), axis.title = element_text(size = 14, face = "bold"))
ggsave("DIABLO_Correlation_Plot_with_RP_new.pdf", plot = p_diablo_cor, width = 6, height = 6)

# ==========================================
# 8. 核心绘图 3：单样本 DARs 差异峰热图 (强制分组隔离)
# ==========================================
# 读取你的差异表 (请确保文件名正确)
dars_df <- read.csv(" Cortex_Consensus_DARs_FDR0.5_FC1.2.csv", stringsAsFactors = FALSE)
significant_peaks <- paste(dars_df$seqnames, dars_df$start, dars_df$end, sep = "_")

# 去全量矩阵中抓取这些峰的数据
target_matrix <- vst_atac_matrix[rownames(vst_atac_matrix) %in% significant_peaks, ]

annotation_col <- data.frame(Group = coldata$Group)
rownames(annotation_col) <- colnames(target_matrix)
ann_colors <- list(Group = c(CAL = "#313695", CIF = "#E31A1C"))

pheatmap(target_matrix,
         scale = "row",                
         cluster_rows = TRUE,          
         cluster_cols = FALSE,         # 关闭列聚类，强制按矩阵原始顺序排列
         gaps_col = 8,                 # 在 CAL8 和 CIF9 之间插入断层白带
         show_rownames = FALSE,        
         show_colnames = TRUE,         
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         color = colorRampPalette(c("#313695", "white", "#E31A1C"))(100),
         border_color = NA,            
         fontsize_col = 10,
         main = "Consensus DARs in Cortex (CIF vs CAL)",
         filename = "Cortex_Consensus_DARs_SampleLevel_Grouped_Heatmap_new.pdf",
         width = 7, height = 9)

# ==========================================
# 9. 导出权重表与附加信息
# ==========================================
write.csv(anno_df_final, "DIABLO_30_30_ATAC_Annotated_new.csv", row.names = FALSE)
write.csv(selectVar(final.diablo, comp = 1)$RNA$value, "DIABLO_30_30_RNA_Weights_new.csv")
write.csv(selectVar(final.diablo, comp = 1)$ATAC$value, "DIABLO_30_30_ATAC_Weights_new.csv")

clean_kegg_results <- function(kegg_results_obj) {
  as.data.frame(kegg_results_obj) %>% filter(Description != "Human papillomavirus infection - Mus musculus (house mouse)")
}

message("🎉 终极发文版流水线全线运行成功！热图和高级散点图已输出至工作目录。")