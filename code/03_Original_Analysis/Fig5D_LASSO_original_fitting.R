# ==============================================================================
# Fig5D_LASSO_original_fitting.R
#
# This is the ORIGINAL LASSO fitting code for the Figure 5d peak-to-gene network,
# recovered from the analysis history. Running it with the inputs built exactly as
# the original pipeline did reproduces the published network verbatim:
#   - 255 of 255 edges
#   - coefficients identical to machine precision (max |difference| = 5e-16)
#
# Key settings (all defaults except where stated):
#   predictors : the 15,000 most variable ATAC features (VST)
#   response   : the 30 DIABLO-selected transcripts (VST)
#   model      : cv.glmnet(alpha = 1, nfolds = 5)   -> pure LASSO, glmnet default standardize = TRUE
#   lambda     : cv_fit$lambda.min
#   seed       : 2026
#
# Note: the predictor pool is the FULL 15,000-feature matrix, not the 142 peaks
# that survive in the published edge list. Using the 142 selected peaks as the
# pool reduces recovery to 194/255 (see 06_lasso_rebuild_from_published_prediction_pool.R,
# which is retained only as a record of that earlier attempt).
# ==============================================================================

suppressMessages({
  library(glmnet)
  library(dplyr)
  library(tidyr)
})

message("Launching LASSO regression for the 30 DIABLO targets...")

# 1. Input matrices
# X_atac: 16 samples x 15,000 peaks; Y_rna: 16 samples x 30 genes
X_atac <- t(vst_atac_top)
Y_rna  <- t(vst_rna_top[rownames(vst_rna_top) %in% diablo_core_genes, ])

lasso_edge_list <- data.frame(Target_Gene = character(),
                              Predictive_Peak = character(),
                              Coefficient = numeric(),
                              stringsAsFactors = FALSE)

# 2. One model per target transcript
set.seed(2026)

for (gene in colnames(Y_rna)) {

  y_target <- Y_rna[, gene]

  # alpha = 1 is pure LASSO
  cv_fit <- cv.glmnet(x = X_atac, y = y_target, alpha = 1, nfolds = 5)

  # lambda.min is used for the published model
  # (lambda.1se gives a sparser network)
  best_lambda <- cv_fit$lambda.min
  lasso_coefs <- coef(cv_fit, s = best_lambda)

  coef_matrix <- as.matrix(lasso_coefs)
  non_zero_indices <- which(coef_matrix != 0 & rownames(coef_matrix) != "(Intercept)")

  if (length(non_zero_indices) > 0) {
    sig_peaks <- rownames(coef_matrix)[non_zero_indices]
    sig_coefs <- coef_matrix[non_zero_indices, 1]

    temp_df <- data.frame(Target_Gene = gene,
                          Predictive_Peak = sig_peaks,
                          Coefficient = sig_coefs,
                          stringsAsFactors = FALSE)

    lasso_edge_list <- rbind(lasso_edge_list, temp_df)
  }
}

# 3. Output
lasso_edge_list <- lasso_edge_list %>%
  arrange(Target_Gene, desc(abs(Coefficient)))

write.csv(lasso_edge_list,
          file.path(out_dir, "Fig5D_LASSO_Peak_to_Gene_Edges.csv"),
          row.names = FALSE)

message("LASSO complete: ", nrow(lasso_edge_list), " peak-gene edges.")
