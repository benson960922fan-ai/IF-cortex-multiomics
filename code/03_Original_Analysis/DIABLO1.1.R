# ==============================================================================
# v6.0 皮层多组学流水线 [方案 A: 5/10 极简靶点] 
# (输入特征: 5000 RNA, 10000 ATAC)
# ==============================================================================

suppressMessages({
  library(DiffBind); library(DESeq2); library(mixOmics); library(dplyr)
  library(matrixStats); library(ChIPseeker); library(GenomicFeatures)
  library(GenomicRanges); library(rtracklayer); library(stringr)
})

# 1. 数据清洗与矩阵提取 (严谨对齐版)
dba_obj <- readRDS("Cortex_Counted_DBA.rds")
atac_raw_df <- dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
rownames(atac_raw_df) <- paste(atac_raw_df$CHR, atac_raw_df$START, atac_raw_df$END, sep = "_")
colnames(atac_raw_df) <- gsub("ALC", "CAL", colnames(atac_raw_df))
colnames(atac_raw_df) <- gsub("IFC", "CIF", colnames(atac_raw_df))

# 严格指定 16 个样本，彻底排除其他列的干扰
atac_counts <- atac_raw_df %>% 
  dplyr::select(CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>% 
  as.matrix() %>% round()

rna_raw_df <- read.delim("gene_count.xls", stringsAsFactors = FALSE)
rna_counts <- rna_raw_df %>% 
  dplyr::select(gene_name, 
                CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>%
  filter(!is.na(gene_name) & gene_name != "") %>% 
  arrange(desc(rowSums(across(where(is.numeric))))) %>%
  distinct(gene_name, .keep_all = TRUE) %>% 
  column_to_rownames("gene_name") %>% as.matrix()

# 验证对齐状态 (如果不报错，说明完全对齐)
if(!identical(colnames(rna_counts), colnames(atac_counts))) stop("🚨 样本列名仍不匹配！")
# 2. VST 转换与特征过滤 (锁定 5000 / 10000)
coldata <- data.frame(Group = factor(ifelse(grepl("CAL", colnames(rna_counts)), "CAL", "CIF"), levels = c("CAL", "CIF")))
rownames(coldata) <- colnames(rna_counts)

dds_rna <- DESeqDataSetFromMatrix(countData = rna_counts, colData = coldata, design = ~ Group)
dds_rna <- dds_rna[rowSums(counts(dds_rna) >= 5) >= 8, ]
vst_rna_top <- assay(vst(dds_rna, blind = FALSE))[names(sort(rowVars(assay(vst(dds_rna, blind = FALSE))), decreasing = TRUE))[1:5000], ]

dds_atac <- DESeqDataSetFromMatrix(countData = atac_counts, colData = coldata, design = ~ Group)
dds_atac <- dds_atac[rowSums(counts(dds_atac) >= 5) >= 8, ]
# 方案 A 锁定 10000 背景
vst_atac_top <- assay(vst(dds_atac, blind = FALSE))[names(sort(rowVars(assay(vst(dds_atac, blind = FALSE))), decreasing = TRUE))[1:10000], ]

X <- list(RNA = t(vst_rna_top), ATAC = t(vst_atac_top))
Y <- coldata$Group
design <- matrix(0.1, ncol = 2, nrow = 2, dimnames = list(names(X), names(X))); diag(design) <- 0 

# 3. 提取最优特征 (5/10) 并运行临时模型抓取 Peak
keepX_optimal <- list(RNA = c(5, 5), ATAC = c(10, 10))
temp.diablo <- block.splsda(X = X, Y = Y, ncomp = 2, keepX = keepX_optimal, design = design)
selected_ATAC <- selectVar(temp.diablo, comp = 1)$ATAC$name

# 4. 智能注释与元件后缀命名
txdb_custom <- makeTxDbFromGFF("/Users/fanyibo/Desktop/3.31_ALL RE/raw__dba/gene.gtf", format = "gtf")
peak_split <- str_split_fixed(selected_ATAC, "_", 3); raw_chr <- peak_split[, 1]
final_chr <- if(any(grepl("chr", seqlevels(txdb_custom)))) { ifelse(grepl("^chr", raw_chr), raw_chr, paste0("chr", raw_chr)) } else { gsub("^chr", "", raw_chr) }

peak_gr <- makeGRangesFromDataFrame(data.frame(chr = final_chr, start = as.numeric(peak_split[, 2]), end = as.numeric(peak_split[, 3]), Peak_ID = selected_ATAC), keep.extra.columns = TRUE)
anno_df <- as.data.frame(annotatePeak(peak_gr, tssRegion = c(-3000, 3000), TxDb = txdb_custom))
gene_map <- as.data.frame(rtracklayer::import("/Users/fanyibo/Desktop/3.31_ALL RE/raw__dba/gene.gtf")) %>% filter(type == "gene") %>% dplyr::select(gene_id, gene_name) %>% distinct(gene_id, .keep_all = TRUE)
anno_df_final <- anno_df %>% left_join(gene_map, by = c("geneId" = "gene_id"))

# 生成智能名称 (如: Bdnf_Distal)
matched_genes <- anno_df_final$gene_name[match(selected_ATAC, anno_df_final$Peak_ID)]
matched_genes[is.na(matched_genes) | matched_genes == ""] <- "Reg"
element_type <- case_when(grepl("Promoter", anno_df_final$annotation[match(selected_ATAC, anno_df_final$Peak_ID)], ignore.case = T) ~ "Promoter", grepl("Distal", anno_df_final$annotation[match(selected_ATAC, anno_df_final$Peak_ID)], ignore.case = T) ~ "Distal", grepl("Intron", anno_df_final$annotation[match(selected_ATAC, anno_df_final$Peak_ID)], ignore.case = T) ~ "Intron", grepl("Exon", anno_df_final$annotation[match(selected_ATAC, anno_df_final$Peak_ID)], ignore.case = T) ~ "Exon", TRUE ~ "Reg")
pretty_atac_names <- make.unique(paste0(matched_genes, "_", element_type))

# 5. 重置 X 矩阵并构建最终模型
X <- list(RNA = t(vst_rna_top), ATAC = t(vst_atac_top)) # 防止历史 NA 污染
colnames(X$ATAC)[match(selected_ATAC, colnames(X$ATAC))] <- pretty_atac_names
final.diablo <- block.splsda(X = X, Y = Y, ncomp = 2, keepX = keepX_optimal, design = design)

# 6. 出图与结果导出 (5/10 专用版式)
pdf("DIABLO_5_10_Cortex.pdf", width = 10, height = 10)
par(pty = "s")
circosPlot(final.diablo, cutoff = 0.7, line = TRUE, color.blocks = c("#1b9e77", "#d95f02"), color.cor = c("#E31A1C", "#313695"), size.labels = 0.8, size.variables = 0.8) # 5个基因字体适中
dev.off()
write.csv(anno_df_final, "DIABLO_5_10_ATAC_Annotated.csv", row.names = FALSE)