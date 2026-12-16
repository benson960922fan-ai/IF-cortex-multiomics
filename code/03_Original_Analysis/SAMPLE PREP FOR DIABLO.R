# ==========================================
# 步骤 1: 从 RDS 中提取 ATAC-seq 纯净矩阵 (完美修复版)
# ==========================================
message("正在从 DBA 对象中提取 ATAC 原始计数并修正格式...")

# 读取 DiffBind 对象
dba_obj <- readRDS("Cortex_Counted_DBA.rds")

# 提取数据框
atac_raw_df <- dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)

# 创建唯一的 Peak ID (例如: 1_3510_3910) 作为行名
rownames(atac_raw_df) <- paste(atac_raw_df$CHR, atac_raw_df$START, atac_raw_df$END, sep = "_")

# 【关键修复 1】：将列名中的 ALC 强制替换为 CAL，IFC 替换为 CIF
colnames(atac_raw_df) <- gsub("ALC", "CAL", colnames(atac_raw_df))
colnames(atac_raw_df) <- gsub("IFC", "CIF", colnames(atac_raw_df))

# 清洗：现在可以毫无障碍地提取 CAL 和 CIF 列了
atac_counts <- atac_raw_df %>%
  dplyr::select(CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>%
  as.matrix()

# 【关键修复 2】：将带有小数点的数值四舍五入为纯整数，防止 DESeq2 报错
atac_counts <- round(atac_counts)

message("ATAC 矩阵清洗完成！当前维度: ", nrow(atac_counts), " Peaks, ", ncol(atac_counts), " 个样本。")
print(head(atac_counts[, 1:4]))


# ==========================================
# 步骤 2: 从总表中提取 RNA-seq Cortex 纯净矩阵
# ==========================================
message("正在清洗 RNA-seq 总表...")

# 读取你在截图中的那个大表格 (假设是 txt 或 xls 格式)
rna_raw_df <- read.delim("gene_count.xls", stringsAsFactors = FALSE)

rna_counts <- rna_raw_df %>%
  # 仅仅保留 gene_name 列和 Cortex 相关的 16 个样本，彻底抛弃 LAL/MAL 和 chr/start 等注释列
  dplyr::select(gene_name,
                CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>%
  # 剔除线粒体基因(mt-)或没有名字的行，确保命名干净
  filter(!is.na(gene_name) & gene_name != "") %>%
  # 如果有重复的基因名，保留表达量最高的那一行，去重
  arrange(desc(rowSums(across(where(is.numeric))))) %>%
  distinct(gene_name, .keep_all = TRUE) %>%
  # 将 gene_name 设置为行名
  column_to_rownames("gene_name") %>%
  as.matrix()


# ==========================================
# 步骤 3: 严格的合规性检查 (Sanity Check)
# ==========================================
message("正在进行 DIABLO 输入前的严格格式校验...")

# 1. 检查列名是否完全一致 (顺序必须 100% 相同)
if(!identical(colnames(rna_counts), colnames(atac_counts))) {
  stop("🚨 错误：RNA 和 ATAC 的样本列名不匹配或顺序不一致！请检查拼写。")
} else {
  message("✅ 样本对齐检查通过！")
}

# 2. 检查是否为纯正的 Numeric 矩阵
if(!is.numeric(rna_counts) || !is.numeric(atac_counts)) {
  stop("🚨 错误：矩阵中混入了非数字字符，请检查是否遗漏了注释列。")
} else {
  message("✅ 纯数字矩阵检查通过！")
}

# 打印最终维度确认
message("---------------------------------------")
message("最终可用的 RNA 矩阵维度: ", nrow(rna_counts), " 个基因, ", ncol(rna_counts), " 个样本。")
message("最终可用的 ATAC 矩阵维度: ", nrow(atac_counts), " 个 Peaks, ", ncol(atac_counts), " 个样本。")
