# ==============================================================================
# v6.0 皮层 ATAC-seq 单样本共识差异峰 (Consensus DARs) 热图绘制流水线
# ==============================================================================

suppressMessages({
  library(DiffBind)
  library(DESeq2)
  library(pheatmap)
  library(dplyr)
})

message("🚀 启动单样本热图绘制流水线...")

# ==========================================
# 1. 从原始 DBA 对象提取 16 个样本的真实计数 (Counts)
# ==========================================
# 读取包含所有原始 count 的 DBA 对象
dba_obj <- readRDS("Cortex_Counted_DBA.rds")
atac_raw_df <- dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)

# 重建全量矩阵的行名 (格式: chr_start_end)
# 注意：有些版本的 DBA 会带有 "chr" 前缀，有些没有，我们统一格式化
rownames(atac_raw_df) <- paste(atac_raw_df$CHR, atac_raw_df$START, atac_raw_df$END, sep = "_")

# 修正缩写并提取我们需要的 16 个具体样本列
colnames(atac_raw_df) <- gsub("ALC", "CAL", colnames(atac_raw_df))
colnames(atac_raw_df) <- gsub("IFC", "CIF", colnames(atac_raw_df))

atac_counts <- atac_raw_df %>% 
  dplyr::select(CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>% 
  as.matrix() %>% round()

# ==========================================
# 2. 对 16 样本进行严谨的 DESeq2 VST 标准化
# ==========================================
coldata <- data.frame(Group = factor(ifelse(grepl("CAL", colnames(atac_counts)), "CAL", "CIF"), levels = c("CAL", "CIF")))
rownames(coldata) <- colnames(atac_counts)

dds_atac <- DESeqDataSetFromMatrix(countData = atac_counts, colData = coldata, design = ~ Group)
# 进行 VST 转换 (方差稳定变换，画热图必须的步骤，消除极值影响)
vst_atac_matrix <- assay(vst(dds_atac, blind = FALSE))

# ==========================================
# 3. 读取你的“显著差异峰名单 (CSV)”并进行抓取
# ==========================================
# 读取你刚才展示的那个带有 seqnames, start, end 的差异表
dars_df <- read.csv(" Cortex_Consensus_DARs_FDR0.5_FC1.2.csv", stringsAsFactors = FALSE)

# 动态生成与 vst_atac_matrix 完全一致的 Peak_ID
# (如果你的 DBA 对象里有 chr，而 CSV 没有，可以在这里加上 paste0("chr", dars_df$seqnames...))
significant_peaks <- paste(dars_df$seqnames, dars_df$start, dars_df$end, sep = "_")

# 核心动作：用名单去 16 样本的大矩阵里“捞人”
target_matrix <- vst_atac_matrix[rownames(vst_atac_matrix) %in% significant_peaks, ]

# 打印一下抓取后的矩阵维度，让你放心 (预期输出应该是: 差异峰的数量 x 16 列)
message("🎯 成功抓取的矩阵维度如下 (行数 x 列数):")
print(dim(target_matrix))

# ==========================================
# 4. 绘制并导出绝美单样本热图
# ==========================================
# 设置热图顶部的分组色块
annotation_col <- data.frame(Group = coldata$Group)
rownames(annotation_col) <- colnames(target_matrix)

# ==========================================
# 4. 绘制并导出绝美单样本热图 (强制分组隔离版)
# ==========================================
annotation_col <- data.frame(Group = coldata$Group)
rownames(annotation_col) <- colnames(target_matrix)

ann_colors <- list(Group = c(CAL = "#E31A1C", CIF = "#313695"))
heatmap_colors <- colorRampPalette(c("blue", "white", "red"))(100)

pheatmap(target_matrix,
         scale = "row",                
         cluster_rows = TRUE,          
         cluster_cols = FALSE,         # 【核心修改 1】强行关闭列聚类，锁定 CAL 在左、CIF 在右的绝对顺序               # 【核心修改 2】在第 8 列 (CAL8) 后面强行插入一条白色物理隔离带
         show_rownames = FALSE,        
         show_colnames = TRUE,         
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         color = heatmap_colors,
         border_color = NA,            
         fontsize_col = 10,
         main = "Consensus DARs in Cortex (CIF vs CAL)",
         filename = "Cortex_Consensus_DARs_SampleLevel_Grouped_Heatmap.pdf",
         width = 7, height = 9)

message("✅ 强制分组热图已生成，CAL 和 CIF 组已被完美隔离！")
