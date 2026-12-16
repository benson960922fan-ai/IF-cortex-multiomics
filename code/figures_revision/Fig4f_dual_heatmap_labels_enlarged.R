library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(tibble)
library(tidyr)

# ==========================================
# 1. Load Core Targets
# ==========================================
targets <- read.csv("Core_Integrated_Targets_Strict.csv", stringsAsFactors = FALSE)
core_genes <- unique(targets$Gene)

# ==========================================
# 2. Read RNA and ATAC Full-Sample Matrices
# ==========================================
rna_raw <- read.delim("IFCgroupvsALCgroup_deg.xls", stringsAsFactors = FALSE, check.names = FALSE)
rna_counts <- rna_raw %>%
  distinct(gene_name, .keep_all = TRUE) %>%
  filter(gene_name != "" & !is.na(gene_name)) %>%
  column_to_rownames("gene_name")

atac_counts <- read.csv("ATAC_Normalized_Counts.csv", row.names = 1, check.names = FALSE)

# ==========================================
# 3. Clean and Subset White-Listed Samples
# ==========================================
rna_samples <- c(paste0("CAL", 1:8), paste0("CIF", 9:16))

rna_mat <- rna_counts[rownames(rna_counts) %in% core_genes, , drop = FALSE] %>%
  dplyr::select(any_of(rna_samples))

atac_mat <- atac_counts[rownames(atac_counts) %in% core_genes, , drop = FALSE] %>%
  dplyr::select(-contains("IFCgroup"), -contains("ALCgroup")) %>%
  dplyr::select(where(is.numeric))

# Intersect rows between RNA and ATAC
common_genes <- intersect(rownames(rna_mat), rownames(atac_mat))

rna_mat <- as.matrix(rna_mat[common_genes, ])
atac_mat <- as.matrix(atac_mat[common_genes, ])
colnames(rna_mat)  <- sub("^CIF", "IF", sub("^CAL", "AL", colnames(rna_mat)))
colnames(atac_mat) <- sub("^IFC", "IF", sub("^ALC", "AL", colnames(atac_mat)))

# ==========================================
# 4. Row-wise Z-score Normalization
# ==========================================
cal_zscore <- function(x) { (x - mean(x, na.rm=TRUE)) / sd(x, na.rm=TRUE) }
rna_z <- t(apply(rna_mat, 1, cal_zscore))
atac_z <- t(apply(atac_mat, 1, cal_zscore))

# ==========================================
# 5. Visual Parameters (Adjust gene name font size here)
# ==========================================
col_rna <- colorRamp2(c(-2, 0, 2), c("#313695", "white", "#E31A1C"))
col_atac <- colorRamp2(c(-2, 0, 2), c("#2b83ba", "white", "#fdae61"))
# ==========================================
# ==========================================
# ==========================================
# 6. Render Dual-Heatmap (ATAC Left with Gene Names, RNA Right)
# ==========================================
h_atac <- Heatmap(atac_z, 
                  name = "ATAC (Z-score)", 
                  col = col_atac,
                  cluster_rows = TRUE, 
                  cluster_columns = FALSE, 
                  show_row_names = FALSE,  # 👈 基因名现在显示在 ATAC 侧（左侧）
                  row_names_gp = gpar(fontsize = 1, fontface = "italic"), # 100个基因用 2.5 或 3.0 大小刚刚好
                  column_names_gp = gpar(fontsize = 12, fontface = "bold"),
                  column_title = "ATAC-seq")

h_rna <- Heatmap(rna_z, 
                 name = "RNA (Z-score)", 
                 col = col_rna,
                 cluster_rows = TRUE, 
                 cluster_columns = FALSE, 
                 show_row_names = TRUE,  # 👈 RNA 侧（右侧）关闭基因名，避免重复
                 row_names_gp = gpar(fontsize = 8, fontface = "italic"), # 100个基因用 2.5 或 3.0 大小刚刚好
                 column_names_gp = gpar(fontsize = 12, fontface = "bold"),
                 column_title = "RNA-seq")

# ==========================================
# 7. Output PDF
# ==========================================
# 100个基因用 height = 12 空间非常充裕
pdf("Fig4f_dual_heatmap_labels8.pdf", width = 9, height = 12)

# 注意顺序：ATAC 放左边，RNA 放右边
draw(h_atac + h_rna, 
     ht_gap = unit(5, "mm"), 
     main_heatmap = "ATAC (Z-score)", # 以 ATAC 的聚类和左侧基因为主轴
     padding = unit(c(2, 2, 2, 20), "mm")) # 左侧留出 20mm 空间给基因名

dev.off()

message("大功告成！基因名已成功移至左侧的 ATAC 侧，快打开 PDF 检查效果吧！")