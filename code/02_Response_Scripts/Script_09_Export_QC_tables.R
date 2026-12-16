#!/usr/bin/env Rscript
# =============================================================================
# export_QC_tables.R
# Exports the tables used in the response to Reviewer 1, comment 1.5:
# per-sample ATAC QC metrics, sample-by-sample correlation matrices, PCA
# coordinates, and the summary statistics quoted in the letter.
# =============================================================================

out <- "/Users/fanyibo/Desktop/response to comments/comment1.5/data"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

## 1. Sample-level correlation matrices ------------------------------------
e <- new.env()
load("/Users/fanyibo/Desktop/A&D revision 2/04_Supporting_Analyses/outputs/QC_objects.RData",
     envir = e)
cor_atac <- get("cor_atac", e); cor_rna <- get("cor_rna", e)

write.csv(round(cor_atac, 4), file.path(out, "02_ATAC_sample_correlation_matrix.csv"))
write.csv(round(cor_rna,  4), file.path(out, "03_RNA_sample_correlation_matrix.csv"))

## 2. PCA coordinates -------------------------------------------------------
vst_atac <- get("vst_atac", e); vst_rna <- get("vst_rna", e)
group <- get("group", e); samples <- get("samples", e)

pca_export <- function(mat, assay) {
  v <- mat[order(apply(mat, 1, var), decreasing = TRUE)[1:5000], ]
  pc <- prcomp(t(v), center = TRUE, scale. = FALSE)
  ve <- 100 * summary(pc)$importance[2, 1:2]
  data.frame(Assay = assay, Sample = colnames(mat), Group = as.character(group),
             PC1 = round(pc$x[, 1], 4), PC2 = round(pc$x[, 2], 4),
             PC1_variance_pct = round(ve[1], 2), PC2_variance_pct = round(ve[2], 2))
}
pca_tab <- rbind(pca_export(vst_atac, "ATAC-seq"), pca_export(vst_rna, "RNA-seq"))
write.csv(pca_tab, file.path(out, "04_PCA_coordinates.csv"), row.names = FALSE)

## 3. Summary statistics ----------------------------------------------------
summ <- function(m, assay) {
  ut <- upper.tri(m); r <- m[ut]
  within <- (outer(group, group, "=="))[ut]
  data.frame(Assay = assay,
             n_samples = nrow(m),
             median_r_all = round(median(r), 4),
             min_r_all = round(min(r), 4),
             median_r_within_group = round(median(r[within]), 4),
             min_r_within_group = round(min(r[within]), 4),
             median_r_between_group = round(median(r[!within]), 4),
             max_r_between_group = round(max(r[!within]), 4))
}
s <- rbind(summ(cor_atac, "ATAC-seq"), summ(cor_rna, "RNA-seq"))
ve_atac <- unique(pca_tab$PC1_variance_pct[pca_tab$Assay == "ATAC-seq"])
ve_rna  <- unique(pca_tab$PC1_variance_pct[pca_tab$Assay == "RNA-seq"])
s$PC1_variance_pct <- c(ve_atac, ve_rna)
s$PC2_variance_pct <- c(unique(pca_tab$PC2_variance_pct[pca_tab$Assay == "ATAC-seq"]),
                        unique(pca_tab$PC2_variance_pct[pca_tab$Assay == "RNA-seq"]))
write.csv(s, file.path(out, "05_QC_summary_statistics.csv"), row.names = FALSE)

## 4. Per-sample ATAC QC (merged from the submitted QC workbook) -----------
suppressPackageStartupMessages(library(openxlsx))
src <- "/Users/fanyibo/Desktop/New Figures/Figure 1/Figure 1/Supplymentary table 1.xlsx"
map  <- read.xlsx(src, sheet = "Mapping_Summary")
frip <- read.xlsx(src, sheet = "FRiP")
tss  <- read.xlsx(src, sheet = "TSS_Enrichment_Score")
lib  <- read.xlsx(src, sheet = "Library_Complexity")
pk   <- read.xlsx(src, sheet = "Peak_Counts_Summary")

names(pk) <- c("Peak_count", "sample_id")
pk$Sample <- sub("^(ALC[0-9]+|IFC[0-9]+).*$", "\\1", as.character(pk$sample_id))
lib$Sample <- sub("\\.bam$", "", as.character(lib$Sample))

q <- map
q <- merge(q, frip[, c("Sample", "FRiP")], by = "Sample", all.x = TRUE)
q <- merge(q, tss[, c("Sample_ID", "TSS_Enrichment_Score")],
           by.x = "Sample", by.y = "Sample_ID", all.x = TRUE)
q <- merge(q, lib[, c("Sample", "NRF", "PBC1", "PBC2")], by = "Sample", all.x = TRUE)
q <- merge(q, pk[, c("Sample", "Peak_count")], by = "Sample", all.x = TRUE)
q$Group <- ifelse(grepl("^IF", q$Sample), "IF", "AL")
q$Mapped_MT_PT <- "not determined (no mitochondrial contig in the reference)"
q <- q[order(q$Sample), c("Sample", "Group", "Clean_reads", "Mapped_MT_PT", "Mapped_non_MT_PT",
                          "Unique_mapped", "Unique_mapped_Deduplicated", "FRiP",
                          "TSS_Enrichment_Score", "NRF", "PBC1", "PBC2", "Peak_count")]
write.csv(q, file.path(out, "01_ATAC_QC_per_sample.csv"), row.names = FALSE)

print(s)
cat("\nwritten to:", out, "\n")
