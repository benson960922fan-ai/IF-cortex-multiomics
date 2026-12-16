#!/usr/bin/env Rscript
# =============================================================================
# 01_qc_pca_correlation.R
#
# Purpose : Rebuild the replicate-level QC requested by Reviewer 1 (Major 5) and
#           the Technical Reviewer (Major 2 / Minor item on heatmap inputs):
#           (i)  variance-stabilised PCA per assay
#           (ii) sample-by-sample Pearson correlation matrices per assay
#           (iii) numeric summary of within- vs between-group similarity
#
# Inputs  : Cortex_Counted_DBA.rds  (DiffBind consensus count matrix, ATAC)
#           gene_count.xls          (featureCounts gene-level matrix, RNA)
#
# Outputs : ../outputs/FigS_QC_PCA_Correlation.pdf / .png
#           ../outputs/TableS_QC_Replicate_Concordance.csv
#           ../outputs/TableS_QC_Variance_Explained.csv
#
# Notes   : VST uses a design of ~Group, blind = TRUE (unsupervised), because this
#           script is purely descriptive QC and must not use group information.
# =============================================================================

suppressPackageStartupMessages({
  library(DiffBind); library(DESeq2); library(matrixStats)
  library(ggplot2); library(pheatmap); library(patchwork); library(ggrepel)
})

root <- "/Users/fanyibo/Desktop"
outdir <- file.path(root, "A&D revision 2/04_Supporting_Analyses/outputs")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## ---------------------------------------------------------------------------
## 1. Load counts
## ---------------------------------------------------------------------------
dba <- readRDS(file.path(root, "A&D revision/mixomics/Cortex_Counted_DBA.rds"))
atac_df <- dba.peakset(dba, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
rownames(atac_df) <- paste(atac_df$CHR, atac_df$START, atac_df$END, sep = "_")

atac_cols <- c(paste0("ALC", 1:8), paste0("IFC", 9:16))
rna_cols  <- c(paste0("CAL", 1:8), paste0("CIF", 9:16))
samples   <- paste0("S", 1:16)                     # common labels for the plots

atac <- as.matrix(atac_df[, atac_cols]); mode(atac) <- "numeric"
colnames(atac) <- samples

rna_df <- read.delim(file.path(root, "A&D revision/mixomics/gene_count.xls"),
                     stringsAsFactors = FALSE)
rna <- as.matrix(rna_df[, rna_cols]); mode(rna) <- "numeric"
rownames(rna) <- make.unique(rna_df$gene_name)
colnames(rna) <- samples

group <- factor(rep(c("AL", "IF"), each = 8), levels = c("AL", "IF"))
coldata <- data.frame(Group = group, row.names = samples)

## ---------------------------------------------------------------------------
## 2. Filter + VST (blind, unsupervised)
## ---------------------------------------------------------------------------
atac_f <- atac[rowSums(atac >= 5) >= 8, ]
rna_f  <- rna[rowSums(rna >= 5) >= 8, ]

vst_atac <- assay(vst(DESeqDataSetFromMatrix(round(atac_f), coldata, ~ Group), blind = TRUE))
vst_rna  <- assay(vst(DESeqDataSetFromMatrix(round(rna_f),  coldata, ~ Group), blind = TRUE))

## ---------------------------------------------------------------------------
## 3. PCA (top 5,000 most variable features per assay)
## ---------------------------------------------------------------------------
pca_plot <- function(vst_mat, title, ntop = 5000) {
  v <- vst_mat[order(rowVars(vst_mat), decreasing = TRUE)[seq_len(min(ntop, nrow(vst_mat)))], ]
  pc <- prcomp(t(v), center = TRUE, scale. = FALSE)
  ve <- 100 * summary(pc)$importance[2, 1:2]
  df <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], Group = group, Sample = samples)
  p <- ggplot(df, aes(PC1, PC2)) +
    geom_point(aes(fill = Group), shape = 21, size = 4, stroke = 0.6, colour = "black") +
    geom_text_repel(aes(label = Sample), size = 2.6, colour = "grey25", max.overlaps = 20) +
    scale_fill_manual(values = c(AL = "#313695", IF = "#E31A1C")) +
    labs(title = title,
         x = sprintf("PC1 (%.1f%% variance)", ve[1]),
         y = sprintf("PC2 (%.1f%% variance)", ve[2])) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
          legend.position = "top")
  list(plot = p, var = ve, pc = pc)
}

pca_atac <- pca_plot(vst_atac, "ATAC-seq (consensus peaks, VST)")
pca_rna  <- pca_plot(vst_rna,  "RNA-seq (genes, VST)")

## ---------------------------------------------------------------------------
## 4. Pearson correlation matrices
## ---------------------------------------------------------------------------
cor_atac <- cor(vst_atac, method = "pearson")
cor_rna  <- cor(vst_rna,  method = "pearson")

ann <- data.frame(Group = group, row.names = samples)
ann_col <- list(Group = c(AL = "#313695", IF = "#E31A1C"))

draw_heat <- function(cmat, title) {
  pheatmap(cmat, annotation_col = ann, annotation_row = ann,
           annotation_colors = ann_col, cluster_rows = TRUE, cluster_cols = TRUE,
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
           breaks = seq(min(cmat), max(cmat), length.out = 101),
           border_color = "white", fontsize = 8, main = "",
           display_numbers = TRUE, number_format = "%.3f", number_color = "black",
           fontsize_number = 5.2, silent = TRUE)
}

h_atac <- draw_heat(cor_atac, "ATAC-seq sample correlation (Pearson, VST)")
h_rna  <- draw_heat(cor_rna,  "RNA-seq sample correlation (Pearson, VST)")

## ---------------------------------------------------------------------------
## 5. Save figures
## ---------------------------------------------------------------------------
library(gridExtra)

panel <- function(g, title) arrangeGrob(g, top = grid::textGrob(title, gp = grid::gpar(fontsize = 10, fontface = "bold")))

# four individual panels (submission-ready)
ggsave(file.path(outdir, "FigS_QC_PCA_ATAC.pdf"), pca_atac$plot, width = 4.2, height = 4.2)
ggsave(file.path(outdir, "FigS_QC_PCA_RNA.pdf"),  pca_rna$plot,  width = 4.2, height = 4.2)
ggsave(file.path(outdir, "FigS_QC_PCA_ATAC.png"), pca_atac$plot, width = 4.2, height = 4.2, dpi = 400)
ggsave(file.path(outdir, "FigS_QC_PCA_RNA.png"),  pca_rna$plot,  width = 4.2, height = 4.2, dpi = 400)

hm_grob <- function(h, title) panel(h$gtable, title)

combo <- arrangeGrob(
  pca_atac$plot,
  pca_rna$plot,
  hm_grob(h_atac, "ATAC-seq sample correlation"),
  hm_grob(h_rna,  "RNA-seq sample correlation"),
  ncol = 2, heights = c(1, 1.15)
)

ggsave(file.path(outdir, "FigS_QC_PCA_Correlation.pdf"), combo, width = 11, height = 10)
ggsave(file.path(outdir, "FigS_QC_PCA_Correlation.png"), combo, width = 11, height = 10, dpi = 400)

## ---------------------------------------------------------------------------
## 6. Numeric summaries
## ---------------------------------------------------------------------------
summarise_cor <- function(cmat, assay) {
  ut <- upper.tri(cmat)
  r  <- cmat[ut]
  within <- (outer(group, group, "=="))[ut]
  data.frame(
    Assay = assay,
    n_samples = nrow(cmat),
    median_r_all = round(median(r), 4),
    min_r_all = round(min(r), 4),
    median_r_within_group = round(median(r[within]), 4),
    min_r_within_group = round(min(r[within]), 4),
    median_r_between_group = round(median(r[!within]), 4),
    max_r_between_group = round(max(r[!within]), 4)
  )
}

tab <- rbind(summarise_cor(cor_atac, "ATAC-seq (consensus peaks, VST)"),
             summarise_cor(cor_rna,  "RNA-seq (genes, VST)"))
write.csv(tab, file.path(outdir, "TableS_QC_Replicate_Concordance.csv"), row.names = FALSE)

var_tab <- data.frame(
  Assay = c("ATAC-seq", "RNA-seq"),
  n_features_tested = c(nrow(atac_f), nrow(rna_f)),
  PC1_percent = round(c(pca_atac$var[1], pca_rna$var[1]), 2),
  PC2_percent = round(c(pca_atac$var[2], pca_rna$var[2]), 2)
)
write.csv(var_tab, file.path(outdir, "TableS_QC_Variance_Explained.csv"), row.names = FALSE)

cat("\n--- replicate concordance ---\n"); print(tab)
cat("\n--- variance explained ---\n"); print(var_tab)

save(list = c("vst_atac", "vst_rna", "group", "samples", "cor_atac", "cor_rna"),
     file = file.path(outdir, "QC_objects.RData"))

sink(file.path(outdir, "sessionInfo_01_QC.txt")); print(sessionInfo()); sink()
cat("\nDONE 01_qc_pca_correlation.R\n")
