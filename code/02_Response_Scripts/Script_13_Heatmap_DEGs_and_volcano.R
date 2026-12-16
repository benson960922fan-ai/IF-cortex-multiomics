library(ggplot2)
library(dplyr)
library(pheatmap)

# ==========================================
# 1. Load Unified Data & Exclude Unwanted Groups
# ==========================================
rna_res <- read.delim("RNAseqdata/Cortex/IFCgroupvsALCgroup_deg.xls", stringsAsFactors = FALSE)

tissue <- "Cortex" # Change to "Muscle" when plotting your muscle datasets

# ==========================================
# 2. Define Thresholds & Calculate Counts
# ==========================================
fc_cutoff <- 1.2
log2fc_cutoff <- log2(fc_cutoff) 
padj_cutoff <- 0.05

# Categorize genes
rna_res <- rna_res %>%
  mutate(
    Significance = case_when(
      padj < padj_cutoff & log2FoldChange > log2fc_cutoff ~ "Up",
      padj < padj_cutoff & log2FoldChange < -log2fc_cutoff ~ "Down",
      TRUE ~ "Not Sig"
    )
  )

# Calculate counts for each category
up_count <- sum(rna_res$Significance == "Up", na.rm = TRUE)
down_count <- sum(rna_res$Significance == "Down", na.rm = TRUE)
ns_count <- sum(rna_res$Significance == "Not Sig", na.rm = TRUE)

# Update the Significance column to include the counts in the legend
rna_res$Significance <- factor(rna_res$Significance, 
                               levels = c("Up", "Down", "Not Sig"),
                               labels = c(paste0("Up: ", up_count), 
                                          paste0("Down: ", down_count), 
                                          paste0("Not Sig: ", ns_count)))

# ==========================================
# 3. Volcano Plot (Smaller Dots, Red/Blue Legend, No Labels)
# ==========================================
# Maintain dynamic base font size per tissue requirement
base_font_size <- ifelse(tissue == "Cortex", 12, 14)

p_volcano <- ggplot(rna_res, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = Significance), alpha = 0.7, size = 0.5) + 
  scale_color_manual(values = setNames(c("red", "blue", "grey80"), levels(rna_res$Significance))) +
  geom_vline(xintercept = c(-log2fc_cutoff, log2fc_cutoff), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "black", alpha = 0.5) +
  theme_bw(base_size = base_font_size) +
  labs(title = paste("RNA-seq Volcano Plot (FC 1.2) -", tissue),
       x = expression("log"[2]*" Fold Change"),
       y = expression("-log"[10]*" (Adjusted P-value)"),
       color = "Gene Count") +
  theme(
    plot.title = element_text(size = base_font_size + 2, face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

ggsave(paste0("RNAseq_Volcano_FC1.2_Clean_", tissue, ".pdf"), plot = p_volcano, width = 8, height = 6, dpi = 300)

# ==========================================
# 4. Prepare Heatmap Matrix (Strictly CIF and CAL groups, sorted together)
# ==========================================
# Keep ONLY significant DEGs (Up and Down)
sig_data <- rna_res %>%
  filter(grepl("Up|Down", Significance))

# Set rownames using the gene column
rownames(sig_data) <- sig_data$gene_name 

# Select ONLY numeric columns to prevent "NAs introduced by coercion"
num_data <- sig_data[, sapply(sig_data, is.numeric)]

# Remove standard statistical columns
stat_cols <- c("X", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
expr_data <- num_data[, !colnames(num_data) %in% stat_cols]

# STRICT FILTERING: 
# 1. MUST contain "CIF" or "CAL"
# 2. MUST NOT contain "IFC" or "ALC"
cols_to_keep <- grepl("CIF|CAL", colnames(expr_data), ignore.case = TRUE) & 
  !grepl("IFC|ALC", colnames(expr_data), ignore.case = TRUE)

expr_data <- expr_data[, cols_to_keep]

# RE-ORDER COLUMNS: Group all CIF columns together first, then all CAL columns together
cif_cols <- grep("CIF", colnames(expr_data), ignore.case = TRUE)
cal_cols <- grep("CAL", colnames(expr_data), ignore.case = TRUE)
expr_data <- expr_data[, c(cif_cols, cal_cols)]

# Convert to numeric matrix safely
expr_matrix <- as.matrix(expr_data)

# Ensure variance calculation ignores any remaining NAs and filters out 0 variance rows
expr_matrix <- expr_matrix[apply(expr_matrix, 1, var, na.rm = TRUE) > 0, ]

# ==========================================
# 5. Create Annotation Data Frame for Heatmap Columns
# ==========================================
# Automatically map each column name to its corresponding group (CIF or CAL)
sample_groups <- ifelse(grepl("CIF", colnames(expr_matrix), ignore.case = TRUE), "CIF", "CAL")

annotation_col <- data.frame(
  Group = factor(sample_groups, levels = c("CIF", "CAL"))
)
rownames(annotation_col) <- colnames(expr_matrix)

# Define custom colors for the annotation bars (e.g., CIF = tomato, CAL = steelblue)
ann_colors <- list(
  Group = c(CIF = "#E41A1C", CAL = "#313695")
)

# ==========================================
# 6. Generate Heatmap Pattern with Annotation Bars
# ==========================================
pdf(paste0("RNAseq_Expression_Heatmap_", tissue, ".pdf"), width = 7, height = 9)

pheatmap(expr_matrix,
         scale = "row",                # Z-score normalization for DEGs
         cluster_rows = TRUE,          
         cluster_cols = FALSE,         # FALSE keeps your explicit CIF-first, CAL-second column ordering
         show_rownames = FALSE,        
         show_colnames = TRUE,         # Will display your sorted CIF and CAL labels together
         annotation_col = annotation_col, # Adds the column group annotation bar above the heatmap
         annotation_colors = ann_colors,  # Applies custom colors to the annotation bar
         color = colorRampPalette(c("blue", "white", "red"))(50),
         border_color = NA,
         main = paste("Significant DEGs Expression Pattern -", tissue)
)

dev.off()

message("Heatmap updated with column group annotations (CIF and CAL colored bars) at the top.")