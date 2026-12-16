# ==============================================================================
# 🎯 Figure 4F: 核心通路批量独立热图生成器 (ATAC/RNA 智能自适应版)
# ==============================================================================
if (!requireNamespace("tidyr", quietly = TRUE)) install.packages("tidyr")
library(pheatmap)
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)

cat("\n🚀 启动单通路批量热图生成引擎...\n")

# ------------------------------------------------------------------------------
# 1. 📂 设定输入文件路径
# ------------------------------------------------------------------------------
kegg_file <- "/Users/fanyibo/Desktop/3.31_ALL RE/Pvalue set/Enrichment_Tables/Cortex_Pval_TOTAL_KEGG.csv"
expr_file <- "/Users/fanyibo/Desktop/3.31_ALL RE/Pvalue set/ATAC_Cortex_Counts_with_Gene.csv"
output_dir <- "/Users/fanyibo/Desktop/3.31_ALL RE/Pvalue set/Enrichment_Tables/" 

# ------------------------------------------------------------------------------
# 2. 🎯 填写您想要【分别】出图的通路列表
# ------------------------------------------------------------------------------
target_pathways <- c(
  "Axon guidance", 
  #"Pathways of neurodegeneration - multiple diseases", 
  "Autophagy - animal",
  "Neurotrophin signaling pathway",
  "Longevity regulating pathway",
  "Long-term potentiation"
)

# ------------------------------------------------------------------------------
# 3. 🧬 智能读取基础数据 (兼容 CSV 与 XLS)
# ------------------------------------------------------------------------------
kegg_data <- read.csv(kegg_file, stringsAsFactors = FALSE)

# 🌟 智能格式识别
if (grepl("\\.csv$", expr_file, ignore.case = TRUE)) {
  expr_data <- read.csv(expr_file, stringsAsFactors = FALSE, check.names = FALSE)
} else {
  expr_data <- read.delim(expr_file, stringsAsFactors = FALSE, check.names = FALSE)
}

# 🌟 智能基因列嗅探 (自动寻找 ATAC 或 RNA 表格中的基因列名)
target_col <- NULL
possible_cols <- c("Target_Gene", "Gene Name", "SYMBOL", "Gene", "Gene_Name", "gene_name", "Annotation", "geneID")
for (col in possible_cols) {
  if (col %in% colnames(expr_data)) {
    target_col <- col
    break
  }
}
if (is.null(target_col)) {
  target_col <- colnames(expr_data)[1] # 实在找不到就默认拿第一列
}
cat(sprintf("✅ 成功锁定基因名所在列：[%s]\n", target_col))

# 提取并清洗基因名，排除干扰行
expr_data$Symbol_Clean <- toupper(trimws(as.character(expr_data[[target_col]])))
expr_data <- expr_data %>% filter(!grepl("GROUP|VS", Symbol_Clean, ignore.case = TRUE))

# 智能提取样本列
sample_cols <- grep("^CIF|^CAL|^IFC|^ALC|^MIF|^MAL", colnames(expr_data), value = TRUE, ignore.case = TRUE)
if(length(sample_cols) == 0) stop("⚠️ 未能识别出样本列！请检查表格中是否包含 CIF/CAL/IFC/ALC 等命名的列。")

group_labels <- ifelse(grepl("^CIF|^IFC|^MIF", sample_cols, ignore.case = TRUE), "IF", "AL")
annotation_col <- data.frame(Group = factor(group_labels, levels = c("IF", "AL")))
rownames(annotation_col) <- sample_cols
ann_colors <- list(Group = c(IF = "#4575b4", AL = "#d73027"))

# ------------------------------------------------------------------------------
# 4. ⚙️ 核心循环：为每一个通路单独画图！
# ------------------------------------------------------------------------------
my_color <- colorRampPalette(c("#4575b4", "white", "#d73027"))(100)

for (current_pathway in target_pathways) {
  cat(sprintf("\n⏳ 正在处理通路: [%s]...\n", current_pathway))
  
  # A. 提取当前通路的基因
  pw_genes <- kegg_data %>%
    filter(Description == current_pathway) %>%
    select(geneID) %>%
    separate_rows(geneID, sep = "[/,]") %>%
    mutate(Symbol_Clean = toupper(trimws(geneID))) %>%
    distinct(Symbol_Clean)
  
  if(nrow(pw_genes) == 0) {
    cat("⚠️ 警告：未找到该通路的基因，跳过...\n")
    next
  }
  
  # B. 去矩阵抓取数据 (ATAC中如果一个基因有多个峰，只取第一个用于展示)
  heatmap_df <- expr_data %>%
    filter(Symbol_Clean %in% pw_genes$Symbol_Clean) %>% 
    distinct(Symbol_Clean, .keep_all = TRUE) %>%        
    column_to_rownames(var = "Symbol_Clean") %>%        
    select(all_of(sample_cols))
  
  expr_matrix <- as.matrix(heatmap_df)
  
  if(nrow(expr_matrix) < 2) {
    cat("⚠️ 警告：该通路匹配到的基因不足 2 个，无法画热图，跳过...\n")
    next
  }
  
  # C. 安全文件名构建
  safe_pw_name <- gsub("[^A-Za-z0-9]", "_", current_pathway)
  safe_pw_name <- gsub("_+", "_", safe_pw_name) 
  out_pdf <- file.path(output_dir, sprintf("Fig4F_ATAC_Cortex_%s.pdf", safe_pw_name))
  
  # D. 动态高度
  dynamic_height <- min(max(4, nrow(expr_matrix) * 0.2 + 2), 15)
  
  # E. 渲染热图
  pheatmap(expr_matrix, 
           scale = "row",              
           color = my_color,
           breaks = seq(-2, 2, length.out = 101), 
           annotation_col = annotation_col,
           annotation_colors = ann_colors,
           cluster_cols = FALSE,       
           cluster_rows = TRUE,        # 基因自动聚类，长得像的 Peak 会挨在一起
           show_rownames = TRUE,
           fontsize_row = 8,           
           show_colnames = TRUE,       
           border_color = NA,          
           main = paste("ATAC Target Peaks:", current_pathway),
           filename = out_pdf,
           width = 6, height = dynamic_height)
  
  cat(sprintf("🎉 成功！已保存: %s\n", out_pdf))
}

cat("\n=================================================================\n")
cat("🏆 批量出图全部完成！去文件夹看看刚出炉的 6 张 ATAC 染色质开放度热图吧！\n")





#=========for muscle==============

# ==============================================================================
# 🎯 Figure 4F: 核心通路批量独立热图生成器 (ATAC/RNA 智能自适应版)
# ==============================================================================
if (!requireNamespace("tidyr", quietly = TRUE)) install.packages("tidyr")
library(pheatmap)
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)

cat("\n🚀 启动单通路批量热图生成引擎...\n")

# ------------------------------------------------------------------------------
# 1. 📂 设定输入文件路径
# ------------------------------------------------------------------------------
kegg_file <- "/Users/fanyibo/Desktop/3.31_ALL RE/Pvalue set/Enrichment_Tables/Muscle_Pval_TOTAL_KEGG.csv"
expr_file <- "/Users/fanyibo/Desktop/3.31_ALL RE/Pvalue set/ATAC_Muscle_Counts_with_Gene.csv"
output_dir <- "/Users/fanyibo/Desktop/3.31_ALL RE/Pvalue set/Enrichment_Tables/" 

# ------------------------------------------------------------------------------
# 2. 🎯 填写您想要【分别】出图的通路列表
# ------------------------------------------------------------------------------
target_pathways <- c(
  "Gap junction", 
  "Rap1 signaling pathway", 
  "Calcium signaling pathway",
  "Circadian entrainment",
  "Neuroactive ligand signaling",
  "Dilated cardiomyopathy",
  "Tight junction",
  "MAPK signaling pathway",
  "Salivary secretion",
  "Glutamatergic synapse",
  "IgSF CAM signaling",
  "Platelet activation",
  "Phospholipase D signaling pathway",
  "Arrhythmogenic right ventricular cardiomyopathy",
  "cAMP signaling pathway",
  "Oxytocin signaling pathway",
  "Morphine addiction",
  "cGMP-PKG signaling pathway",
  "Insulin secretion"
)

# ------------------------------------------------------------------------------
# 3. 🧬 智能读取基础数据 (兼容 CSV 与 XLS)
# ------------------------------------------------------------------------------
kegg_data <- read.csv(kegg_file, stringsAsFactors = FALSE)

# 🌟 智能格式识别
if (grepl("\\.csv$", expr_file, ignore.case = TRUE)) {
  expr_data <- read.csv(expr_file, stringsAsFactors = FALSE, check.names = FALSE)
} else {
  expr_data <- read.delim(expr_file, stringsAsFactors = FALSE, check.names = FALSE)
}

# 🌟 智能基因列嗅探 (自动寻找 ATAC 或 RNA 表格中的基因列名)
target_col <- NULL
possible_cols <- c("Target_Gene", "Gene Name", "SYMBOL", "Gene", "Gene_Name", "gene_name", "Annotation", "geneID")
for (col in possible_cols) {
  if (col %in% colnames(expr_data)) {
    target_col <- col
    break
  }
}
if (is.null(target_col)) {
  target_col <- colnames(expr_data)[1] # 实在找不到就默认拿第一列
}
cat(sprintf("✅ 成功锁定基因名所在列：[%s]\n", target_col))

# 提取并清洗基因名，排除干扰行
expr_data$Symbol_Clean <- toupper(trimws(as.character(expr_data[[target_col]])))
expr_data <- expr_data %>% filter(!grepl("GROUP|VS", Symbol_Clean, ignore.case = TRUE))

# 智能提取样本列
sample_cols <- grep("^MIF|^MAL|^IFM|^ALM", colnames(expr_data), value = TRUE, ignore.case = TRUE)
if(length(sample_cols) == 0) stop("⚠️ 未能识别出样本列！请检查表格中是否包含 CIF/CAL/IFC/ALC 等命名的列。")

group_labels <- ifelse(grepl("^CIF|^IFC|^MIF", sample_cols, ignore.case = TRUE), "IF", "AL")
annotation_col <- data.frame(Group = factor(group_labels, levels = c("IF", "AL")))
rownames(annotation_col) <- sample_cols
ann_colors <- list(Group = c(IF = "#4575b4", AL = "#d73027"))

# ------------------------------------------------------------------------------
# 4. ⚙️ 核心循环：为每一个通路单独画图！
# ------------------------------------------------------------------------------
my_color <- colorRampPalette(c("#4575b4", "white", "#d73027"))(100)

for (current_pathway in target_pathways) {
  cat(sprintf("\n⏳ 正在处理通路: [%s]...\n", current_pathway))
  
  # A. 提取当前通路的基因
  pw_genes <- kegg_data %>%
    filter(Description == current_pathway) %>%
    select(geneID) %>%
    separate_rows(geneID, sep = "[/,]") %>%
    mutate(Symbol_Clean = toupper(trimws(geneID))) %>%
    distinct(Symbol_Clean)
  
  if(nrow(pw_genes) == 0) {
    cat("⚠️ 警告：未找到该通路的基因，跳过...\n")
    next
  }
  
  # B. 去矩阵抓取数据 (ATAC中如果一个基因有多个峰，只取第一个用于展示)
  heatmap_df <- expr_data %>%
    filter(Symbol_Clean %in% pw_genes$Symbol_Clean) %>% 
    distinct(Symbol_Clean, .keep_all = TRUE) %>%        
    column_to_rownames(var = "Symbol_Clean") %>%        
    select(all_of(sample_cols))
  
  expr_matrix <- as.matrix(heatmap_df)
  
  if(nrow(expr_matrix) < 2) {
    cat("⚠️ 警告：该通路匹配到的基因不足 2 个，无法画热图，跳过...\n")
    next
  }
  
  # C. 安全文件名构建
  safe_pw_name <- gsub("[^A-Za-z0-9]", "_", current_pathway)
  safe_pw_name <- gsub("_+", "_", safe_pw_name) 
  out_pdf <- file.path(output_dir, sprintf("Fig4F_ATAC_Muscle_%s.pdf", safe_pw_name))
  
  # D. 动态高度
  dynamic_height <- min(max(4, nrow(expr_matrix) * 0.2 + 2), 15)
  
  # E. 渲染热图
  pheatmap(expr_matrix, 
           scale = "row",              
           color = my_color,
           breaks = seq(-2, 2, length.out = 101), 
           annotation_col = annotation_col,
           annotation_colors = ann_colors,
           cluster_cols = FALSE,       
           cluster_rows = TRUE,        # 基因自动聚类，长得像的 Peak 会挨在一起
           show_rownames = TRUE,
           fontsize_row = 8,           
           show_colnames = TRUE,       
           border_color = NA,          
           main = paste("ATAC Target Peaks:", current_pathway),
           filename = out_pdf,
           width = 6, height = dynamic_height)
  
  cat(sprintf("🎉 成功！已保存: %s\n", out_pdf))
}

cat("\n=================================================================\n")
cat("🏆 批量出图全部完成！去文件夹看看刚出炉的 6 张 ATAC 染色质开放度热图吧！\n")

