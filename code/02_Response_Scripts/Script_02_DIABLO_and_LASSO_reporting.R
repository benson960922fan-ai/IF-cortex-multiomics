#!/usr/bin/env Rscript
# =============================================================================
# 02_diablo_lasso_reporting.R
#
# Purpose : Supply the DIABLO / LASSO procedures that were missing from the
#           Methods (Reviewer 1, Major 2; Technical Reviewer, Major 1-2) and
#           test whether the reported cross-block component correlation survives
#           adjustment for feeding group.
#
# Sections
#   A. Input reconstruction (identical to the submitted pipeline)
#   B. Reproduction of the reported model (R = 0.976)
#   C. Nested cross-validation tuning of keepX  (tune.block.splsda)
#   D. Cross-validated performance of the tuned model (perf)
#   E. Feature stability under repeated subsampling
#   F. Group-adjusted sensitivity analysis:
#        F1  components after within-group centring
#        F2  permutation null for the component correlation
#   G. LASSO (one model per target transcript) with leave-one-out lambda
#      selection, plus selection stability
#
# Outputs : outputs/TableS_DIABLO_Tuning.csv
#           outputs/TableS_DIABLO_CVPerformance.csv
#           outputs/TableS_DIABLO_Stability.csv
#           outputs/TableS_DIABLO_GroupAdjusted.csv
#           outputs/TableS_LASSO_Edges_WithStability.csv
#           outputs/FigS_DIABLO_Stability.pdf/.png
# =============================================================================

suppressPackageStartupMessages({
  library(mixOmics); library(DiffBind); library(DESeq2); library(matrixStats)
  library(glmnet); library(ggplot2); library(dplyr); library(tidyr)
})

set.seed(20261107)
root    <- "/Users/fanyibo/Desktop"
outdir  <- file.path(root, "A&D revision 2/04_Supporting_Analyses/outputs")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
cache   <- file.path(outdir, "cache"); dir.create(cache, showWarnings = FALSE)

## ===========================================================================
## A. INPUT RECONSTRUCTION
## ===========================================================================
rds_cache <- file.path(cache, "X_blocks.rds")

if (!file.exists(rds_cache)) {
  dba <- readRDS(file.path(root, "A&D revision/mixomics/Cortex_Counted_DBA.rds"))
  atac_df <- dba.peakset(dba, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
  rownames(atac_df) <- paste(atac_df$CHR, atac_df$START, atac_df$END, sep = "_")
  atac_cols <- c(paste0("ALC", 1:8), paste0("IFC", 9:16))
  atac <- as.matrix(atac_df[, atac_cols]); mode(atac) <- "numeric"

  rna_df <- read.delim(file.path(root, "A&D revision/mixomics/gene_count.xls"),
                       stringsAsFactors = FALSE)
  rna_cols <- c(paste0("CAL", 1:8), paste0("CIF", 9:16))
  rna <- as.matrix(rna_df[, rna_cols]); mode(rna) <- "numeric"
  rownames(rna) <- make.unique(rna_df$gene_name)

  samples <- atac_cols; colnames(atac) <- samples; colnames(rna) <- samples
  coldata <- data.frame(Group = factor(rep(c("AL", "IF"), each = 8),
                                       levels = c("AL", "IF")), row.names = samples)

  ## feature filtering: >= 5 counts in >= 8 of 16 libraries (both blocks)
  atac_f <- atac[rowSums(atac >= 5) >= 8, ]
  rna_f  <- rna[rowSums(rna >= 5) >= 8, ]

  ## VST (DESeq2), design ~ Group, blind = FALSE (as in the submitted pipeline)
  vst_atac_all <- assay(vst(DESeqDataSetFromMatrix(round(atac_f), coldata, ~ Group), blind = FALSE))
  vst_rna_all  <- assay(vst(DESeqDataSetFromMatrix(round(rna_f),  coldata, ~ Group), blind = FALSE))

  ## top-variance feature pre-selection (unsupervised)
  sel_rna  <- order(rowVars(vst_rna_all),  decreasing = TRUE)[1:5000]
  sel_atac <- order(rowVars(vst_atac_all), decreasing = TRUE)[1:15000]

  X <- list(RNA  = t(vst_rna_all[sel_rna, ]),
            ATAC = t(vst_atac_all[sel_atac, ]))
  Y <- coldata$Group

  save(X, Y, coldata, vst_atac_all, vst_rna_all, sel_rna, sel_atac,
       file = rds_cache)
} else {
  load(rds_cache)
}

cat("RNA block:", dim(X$RNA), " ATAC block:", dim(X$ATAC), "\n")

design <- matrix(0.1, ncol = 2, nrow = 2, dimnames = list(names(X), names(X)))
diag(design) <- 0

## ===========================================================================
## B. REPRODUCE THE SUBMITTED MODEL
## ===========================================================================
keepX_submitted <- list(RNA = c(30, 30), ATAC = c(30, 30))
m_sub <- block.splsda(X = X, Y = Y, ncomp = 2, keepX = keepX_submitted, design = design)
R_sub <- cor(m_sub$variates$RNA[, 1], m_sub$variates$ATAC[, 1])
R_sub_p <- cor.test(m_sub$variates$RNA[, 1], m_sub$variates$ATAC[, 1])$p.value
cat(sprintf("Reproduced submitted model: R = %.4f (p = %.3g)\n", R_sub, R_sub_p))

## ===========================================================================
## C. NESTED CROSS-VALIDATION TUNING OF keepX
## ===========================================================================
tune_file <- file.path(cache, "tune_result.rds")
if (!file.exists(tune_file)) {
  grid <- c(5, 10, 15, 20, 30, 50)
  t0 <- Sys.time()
  tuned <- tune.block.splsda(
    X = X, Y = Y, ncomp = 2,
    test.keepX = list(RNA = grid, ATAC = grid),
    validation = "Mfold", folds = 5, nrepeat = 5,
    design = design, measure = "BER", progressBar = FALSE)
  save(tuned, file = tune_file)
  cat("tuning took", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
} else load(tune_file)

keepX_tuned <- tuned$choice.keepX
cat("tuned keepX:", keepX_tuned$RNA, "/", keepX_tuned$ATAC, "\n")

## tuning table (mean BER for each candidate combination, component 1)
er <- tuned$error.rate
if (is.list(er) && !is.data.frame(er)) er <- er[[length(er)]]
tune_tab <- as.data.frame(er, check.names = FALSE)
tune_tab <- cbind(candidate = rownames(tune_tab), tune_tab)
write.csv(tune_tab, file.path(outdir, "TableS_DIABLO_Tuning.csv"), row.names = FALSE)

## ===========================================================================
## D. CROSS-VALIDATED PERFORMANCE OF THE TUNED MODEL
## ===========================================================================
perf_file <- file.path(cache, "perf_result.rds")
if (!file.exists(perf_file)) {
  m_tuned <- block.splsda(X = X, Y = Y, ncomp = 2, keepX = keepX_tuned, design = design)
  perf_res <- perf(m_tuned, validation = "Mfold", folds = 5, nrepeat = 10,
                   progressBar = FALSE, dist = "max.dist")
  save(m_tuned, perf_res, file = perf_file)
} else load(perf_file)

R_tuned <- cor(m_tuned$variates$RNA[, 1], m_tuned$variates$ATAC[, 1])

ber_vec <- as.numeric(perf_res$WeightedVote.error.rate$max.dist["Overall.BER", ])
cv_tab <- data.frame(
  Component = c("comp1", "comp2"),
  BER = ber_vec,
  Accuracy = 1 - ber_vec,
  RNA_keepX = keepX_tuned$RNA,
  ATAC_keepX = keepX_tuned$ATAC,
  Component_R = c(round(R_tuned, 4),
                  round(cor(m_tuned$variates$RNA[, 2], m_tuned$variates$ATAC[, 2]), 4))
)
write.csv(cv_tab, file.path(outdir, "TableS_DIABLO_CVPerformance.csv"), row.names = FALSE)
cat("\nCV performance:\n"); print(cv_tab)

## ===========================================================================
## E. FEATURE STABILITY (repeated 4/5 subsampling, comp 1)
## ===========================================================================
stab_file <- file.path(cache, "stability.rds")
if (!file.exists(stab_file)) {
  set.seed(11)
  B <- 100
  n <- nrow(X$RNA)
  rna_sel <- matrix(0, nrow = B, ncol = ncol(X$RNA),
                    dimnames = list(NULL, colnames(X$RNA)))
  atac_sel <- matrix(0, nrow = B, ncol = ncol(X$ATAC),
                     dimnames = list(NULL, colnames(X$ATAC)))
  for (b in seq_len(B)) {
    idx <- sample(seq_len(n), size = floor(0.8 * n), replace = FALSE)
    Xb <- lapply(X, function(z) z[idx, , drop = FALSE])
    mb <- try(block.splsda(X = Xb, Y = Y[idx], ncomp = 2,
                           keepX = keepX_tuned, design = design), silent = TRUE)
    if (inherits(mb, "try-error")) next
    rna_sel[b, selectVar(mb, comp = 1)$RNA$name] <- 1
    atac_sel[b, selectVar(mb, comp = 1)$ATAC$name] <- 1
  }
  stability <- list(rna = colMeans(rna_sel), atac = colMeans(atac_sel))
  save(stability, rna_sel, atac_sel, file = stab_file)
} else load(stab_file)

stab_tab <- bind_rows(
  data.frame(Block = "RNA",  Feature = names(stability$rna),
             Selection_frequency = round(as.numeric(stability$rna), 3),
             Weight_comp1 = as.numeric(m_tuned$loadings$RNA[, 1][names(stability$rna)])),
  data.frame(Block = "ATAC", Feature = names(stability$atac),
             Selection_frequency = round(as.numeric(stability$atac), 3),
             Weight_comp1 = as.numeric(m_tuned$loadings$ATAC[, 1][names(stability$atac)]))
) %>% arrange(Block, desc(Selection_frequency))
write.csv(stab_tab, file.path(outdir, "TableS_DIABLO_Stability.csv"), row.names = FALSE)

cat("\nStable RNA features (freq >= 0.8):", sum(stability$rna >= 0.8),
    "of", length(stability$rna), "\n")
cat("Stable ATAC features (freq >= 0.8):", sum(stability$atac >= 0.8),
    "of", length(stability$atac), "\n")

## stability figure
p_stab <- stab_tab %>%
  mutate(Selected = Selection_frequency >= 0.8) %>%
  ggplot(aes(x = reorder(Feature, Selection_frequency), y = Selection_frequency,
             fill = Block)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0.8, linetype = "dashed", colour = "grey30") +
  coord_flip() +
  facet_wrap(~ Block, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c(RNA = "#E31A1C", ATAC = "grey45")) +
  labs(x = NULL, y = "Selection frequency (100 subsamples, 80% of samples)",
       title = "Feature stability of DIABLO component 1") +
  theme_bw(base_size = 8) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"))

ggsave(file.path(outdir, "FigS_DIABLO_Stability.pdf"), p_stab, width = 8, height = 9)
ggsave(file.path(outdir, "FigS_DIABLO_Stability.png"), p_stab, width = 8, height = 9, dpi = 400)

## ===========================================================================
## F. GROUP-ADJUSTED SENSITIVITY
## ===========================================================================
## F1. Remove the group mean from every feature, then refit the identical model.
center_within_group <- function(M, g) {
  out <- M
  for (lv in levels(g)) {
    i <- which(g == lv)
    out[i, ] <- sweep(M[i, , drop = FALSE], 2, colMeans(M[i, , drop = FALSE]), "-")
  }
  out
}
Xc <- list(RNA  = center_within_group(X$RNA,  Y),
           ATAC = center_within_group(X$ATAC, Y))

m_adj <- block.splsda(X = Xc, Y = Y, ncomp = 2, keepX = keepX_tuned, design = design)
R_adj <- cor(m_adj$variates$RNA[, 1], m_adj$variates$ATAC[, 1])

perf_adj <- perf(m_adj, validation = "Mfold", folds = 5, nrepeat = 10,
                 progressBar = FALSE, dist = "max.dist")
ber_adj <- as.numeric(perf_adj$WeightedVote.error.rate$max.dist["Overall.BER", ])

## F2. Permutation null for the component correlation (labels shuffled)
perm_file <- file.path(cache, "perm_null.rds")
if (!file.exists(perm_file)) {
  set.seed(99)
  nperm <- 199
  Rnull <- numeric(nperm)
  for (p in seq_len(nperm)) {
    Yp <- sample(Y)
    mp <- try(block.splsda(X = X, Y = Yp, ncomp = 2, keepX = keepX_tuned,
                           design = design), silent = TRUE)
    Rnull[p] <- if (inherits(mp, "try-error")) NA else
      cor(mp$variates$RNA[, 1], mp$variates$ATAC[, 1])
  }
  save(Rnull, file = perm_file)
} else load(perm_file)

p_perm <- (1 + sum(Rnull >= R_tuned, na.rm = TRUE)) / (1 + sum(!is.na(Rnull)))

ga_tab <- data.frame(
  Analysis = c("As submitted (keepX = 30/30)",
               "Tuned keepX, full data",
               "Tuned keepX, after within-group centring",
               "Permutation null (group labels shuffled, n = 199)"),
  Component1_R = c(round(R_sub, 4), round(R_tuned, 4), round(R_adj, 4),
                   round(median(Rnull, na.rm = TRUE), 4)),
  Null_95th_percentile = c(NA, NA, NA, round(quantile(Rnull, 0.95, na.rm = TRUE), 4)),
  CV_BER_comp1 = c(NA, cv_tab$BER[1], ber_adj[1], NA),
  CV_BER_comp2 = c(NA, cv_tab$BER[2], ber_adj[2], NA),
  Permutation_p = c(NA, p_perm, NA, NA)
)
write.csv(ga_tab, file.path(outdir, "TableS_DIABLO_GroupAdjusted.csv"), row.names = FALSE)
cat("\nGroup-adjusted sensitivity:\n"); print(ga_tab)

## ===========================================================================
## G. LASSO WITH SPECIFIED TUNING AND STABILITY
## ===========================================================================
## Response = the 30 transcripts selected on DIABLO component 1 (same targets as
## the submitted network). Predictors = the 30 ATAC features of component 1.
rna_feats  <- selectVar(m_tuned, comp = 1)$RNA$name
atac_feats <- selectVar(m_tuned, comp = 1)$ATAC$name

Ymat <- X$RNA[, rna_feats, drop = FALSE]
Xmat <- scale(X$ATAC[, atac_feats, drop = FALSE])   # predictors standardised

fit_one <- function(x, y, idx = NULL, nfolds = nrow(x)) {
  if (!is.null(idx)) { x <- x[idx, , drop = FALSE]; y <- y[idx] }
  cv <- cv.glmnet(x, y, family = "gaussian", alpha = 1, standardize = FALSE,
                  nfolds = min(nfolds, nrow(x)), type.measure = "mse")
  cf <- as.matrix(coef(cv, s = "lambda.min"))[-1, 1]
  list(coef = cf, lambda = cv$lambda.min, cv = cv)
}

set.seed(7)
edge_list <- list()
for (g in rna_feats) {
  fit <- fit_one(Xmat, Ymat[, g])
  nz <- which(fit$coef != 0)
  if (length(nz) == 0) next
  edge_list[[g]] <- data.frame(
    Target_Transcript = g,
    Predictive_ATAC_feature = colnames(Xmat)[nz],
    Coefficient = as.numeric(fit$coef[nz]),
    Lambda_min = fit$lambda,
    Samples = nrow(Xmat)
  )
}
edges <- bind_rows(edge_list)

## stability of edge selection: 200 subsamples of 12 animals (75%)
set.seed(8)
B <- 200
sub_idx <- replicate(B, sample(nrow(Xmat), size = 12, replace = FALSE), simplify = FALSE)
freq <- matrix(0, nrow = ncol(Xmat), ncol = ncol(Ymat),
               dimnames = list(colnames(Xmat), colnames(Ymat)))
for (b in seq_len(B)) {
  idx <- sub_idx[[b]]
  for (g in colnames(Ymat)) {
    cf <- try(fit_one(Xmat, Ymat[, g], idx = idx, nfolds = 6), silent = TRUE)
    if (inherits(cf, "try-error")) next
    freq[names(cf$coef)[cf$coef != 0], g] <- freq[names(cf$coef)[cf$coef != 0], g] + 1
  }
}
freq <- freq / B

edges$Selection_frequency <- mapply(function(p, g) freq[p, g],
                                    edges$Predictive_ATAC_feature,
                                    edges$Target_Transcript)
edges <- edges %>% arrange(desc(abs(Coefficient)))
write.csv(edges, file.path(outdir, "TableS_LASSO_Edges_WithStability.csv"), row.names = FALSE)

cat("\nLASSO: ", nrow(edges), "edges across", length(unique(edges$Target_Transcript)),
    "transcripts and", length(unique(edges$Predictive_ATAC_feature)), "ATAC features\n")
cat("Edges with selection frequency >= 0.8:",
    sum(edges$Selection_frequency >= 0.8), "\n")

## summary written for the response letter
sink(file.path(outdir, "DIABLO_LASSO_summary.txt"))
cat("=== DIABLO ===\n")
cat(sprintf("Features entering the model: RNA %d, ATAC %d (top-variance VST features)\n",
            ncol(X$RNA), ncol(X$ATAC)))
cat(sprintf("Reproduced submitted keepX 30/30 model: R = %.4f\n", R_sub))
cat(sprintf("Tuned keepX (5-fold, 5 repeats, BER): RNA = %s, ATAC = %s\n",
            paste(keepX_tuned$RNA, collapse = ","), paste(keepX_tuned$ATAC, collapse = ",")))
cat(sprintf("Tuned model component 1 R = %.4f; component 2 R = %.4f\n", R_tuned,
            cor(m_tuned$variates$RNA[, 2], m_tuned$variates$ATAC[, 2])))
cat(sprintf("CV BER comp1 = %.3f, comp2 = %.3f\n", cv_tab$BER[1], cv_tab$BER[2]))
cat(sprintf("Stable features (freq >= 0.8): RNA %d/%d, ATAC %d/%d\n",
            sum(stability$rna >= 0.8), length(stability$rna),
            sum(stability$atac >= 0.8), length(stability$atac)))
cat(sprintf("After within-group centring: R = %.4f, CV BER comp1 = %.3f\n", R_adj, ber_adj[1]))
cat(sprintf("Permutation p for component correlation: %.3f\n", p_perm))
cat("\n=== LASSO ===\n")
cat(sprintf("%d edges; median |coefficient| = %.3f; edges with freq >= 0.8: %d (%.1f%%)\n",
            nrow(edges), median(abs(edges$Coefficient)),
            sum(edges$Selection_frequency >= 0.8),
            100 * mean(edges$Selection_frequency >= 0.8)))
sink()

sink(file.path(outdir, "sessionInfo_02_DIABLO.txt")); print(sessionInfo()); sink()
save(m_sub, m_tuned, perf_res, m_adj, R_sub, R_tuned, R_adj, p_perm,
     file = file.path(outdir, "DIABLO_models.RData"))
cat("\nDONE 02_diablo_lasso_reporting.R\n")
