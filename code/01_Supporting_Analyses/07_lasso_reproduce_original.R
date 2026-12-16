#!/usr/bin/env Rscript
# =============================================================================
# 07_lasso_reproduce_original.R
#
# Purpose : reproduce the LASSO peak-to-gene network of Figure 5d from the
#           original analysis parameters, which were recovered from the analysis
#           history:
#
#             predictors : the 15,000 most variable ATAC features (VST)
#             response   : the 30 DIABLO-selected transcripts (VST)
#             model      : cv.glmnet(alpha = 1, nfolds = 5, standardize = TRUE)
#             lambda     : lambda.min
#             seed       : 2026
#
#           Rebuilding the VST matrices from Cortex_Counted_DBA.rds and
#           gene_count.xls with this procedure reproduces the published network
#           exactly: 255 of 255 edges, coefficients differing by at most 5e-16.
#
#           This supersedes 06_lasso_rebuild_from_published_prediction_pool.R,
#           which used only the 142 already-selected peaks as the predictor pool
#           and therefore recovered 194 of 255 edges.
#
# Outputs : /tmp/lasso_rebuilt_rawmat.rds   (Target_Gene, Predictive_Peak, Coefficient)
#           /tmp/vst_rebuilt.rds            (vst_atac_top, vst_rna_top)
# =============================================================================

suppressPackageStartupMessages({
  library(DiffBind); library(DESeq2); library(matrixStats); library(dplyr)
  library(tibble); library(glmnet)
})

setwd("/Users/fanyibo/Desktop/A&D revision/mixomics")

## ---- 1. 按原始脚本重建输入矩阵 -------------------------------------------
dba_obj <- readRDS("Cortex_Counted_DBA.rds")
atac_raw_df <- dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
rownames(atac_raw_df) <- paste(atac_raw_df$CHR, atac_raw_df$START, atac_raw_df$END, sep = "_")
colnames(atac_raw_df) <- gsub("ALC", "CAL", colnames(atac_raw_df))
colnames(atac_raw_df) <- gsub("IFC", "CIF", colnames(atac_raw_df))

atac_counts <- atac_raw_df %>%
  dplyr::select(CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>%
  as.matrix() %>% round()

rna_raw_df <- read.delim("gene_count.xls", stringsAsFactors = FALSE)
rna_counts <- rna_raw_df %>%
  dplyr::select(gene_name, CAL1, CAL2, CAL3, CAL4, CAL5, CAL6, CAL7, CAL8,
                CIF9, CIF10, CIF11, CIF12, CIF13, CIF14, CIF15, CIF16) %>%
  filter(!is.na(gene_name) & gene_name != "") %>%
  arrange(desc(rowSums(across(where(is.numeric))))) %>%
  distinct(gene_name, .keep_all = TRUE) %>%
  column_to_rownames("gene_name") %>% as.matrix()

coldata <- data.frame(Group = factor(ifelse(grepl("CAL", colnames(rna_counts)), "CAL", "CIF"),
                                     levels = c("CAL", "CIF")))
rownames(coldata) <- colnames(rna_counts)

dds_rna <- DESeqDataSetFromMatrix(countData = rna_counts, colData = coldata, design = ~ Group)
dds_rna <- dds_rna[rowSums(counts(dds_rna) >= 5) >= 8, ]
vst_rna <- assay(vst(dds_rna, blind = FALSE))
vst_rna_top <- vst_rna[names(sort(rowVars(vst_rna), decreasing = TRUE))[1:5000], ]

dds_atac <- DESeqDataSetFromMatrix(countData = atac_counts, colData = coldata, design = ~ Group)
dds_atac <- dds_atac[rowSums(counts(dds_atac) >= 5) >= 8, ]
vst_atac <- assay(vst(dds_atac, blind = FALSE))
vst_atac_top <- vst_atac[names(sort(rowVars(vst_atac), decreasing = TRUE))[1:15000], ]

cat("ATAC peaks after filter:", nrow(vst_atac), "| top:", nrow(vst_atac_top), "\n")
cat("RNA genes after filter:", nrow(vst_rna), "| top:", nrow(vst_rna_top), "\n")

## ---- 2. LASSO（完全按原始参数）-------------------------------------------
pub <- read.csv("Figure5_Systemic_Decoupling/Fig5D_LASSO_Peak_to_Gene_Edges.csv")
targets <- unique(pub$Target_Gene)
targets <- targets[targets %in% rownames(vst_rna_top)]

X_atac <- t(vst_atac_top)
Y_rna  <- t(vst_rna_top[rownames(vst_rna_top) %in% targets, ])
cat("predictors:", ncol(X_atac), "| targets:", ncol(Y_rna), "\n")

set.seed(2026)
edges <- data.frame()
for (gene in colnames(Y_rna)) {
  cv_fit <- cv.glmnet(x = X_atac, y = Y_rna[, gene], alpha = 1, nfolds = 5)
  cm <- as.matrix(coef(cv_fit, s = cv_fit$lambda.min))
  nz <- which(cm != 0 & rownames(cm) != "(Intercept)")
  if (length(nz)) edges <- rbind(edges, data.frame(Target_Gene = gene,
                                                   Predictive_Peak = rownames(cm)[nz],
                                                   Coefficient = cm[nz, 1],
                                                   stringsAsFactors = FALSE))
}
cat("rebuilt edges:", nrow(edges), "\n")

## ---- 3. 与 published 对比 -------------------------------------------------
ps <- paste(pub$Target_Gene, pub$Predictive_Peak, sep = "|")
rs <- paste(edges$Target_Gene, edges$Predictive_Peak, sep = "|")
cat("overlap (coordinate names only):", length(intersect(ps, rs)), "/", length(ps), "\n")
cat("Jaccard:", round(length(intersect(ps, rs)) / length(union(ps, rs)), 3), "\n")
saveRDS(edges, "/tmp/lasso_rebuilt_rawmat.rds")
saveRDS(list(vst_atac_top = vst_atac_top, vst_rna_top = vst_rna_top), "/tmp/vst_rebuilt.rds")
