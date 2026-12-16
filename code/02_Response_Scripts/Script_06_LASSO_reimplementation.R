#!/usr/bin/env Rscript
# =============================================================================
# 06_lasso_rebuild_from_published_prediction_pool.R
#
# Purpose : the LASSO fitting code behind Figure 5d/5e was not retained, so the
#           published network cannot be reproduced as submitted. This script
#           reconstructs the *documented* inputs (the 142 predictive features and
#           30 target transcripts listed in Fig5D_LASSO_Peak_to_Gene_Edges.csv)
#           and refits the network with an explicitly specified procedure:
#           per-transcript cv.glmnet(alpha = 1), leave-one-out lambda selection,
#           plus selection stability from repeated subsampling.
#
# Outputs : outputs/TableS_LASSO_Rebuild_Edges.csv
#           outputs/TableS_LASSO_Rebuild_Summary.csv
#           outputs/log_06_lasso_rebuild.txt
# =============================================================================

suppressPackageStartupMessages({
  library(mixOmics); library(glmnet); library(dplyr); library(tidyr); library(stringr)
})

root    <- "/Users/fanyibo/Desktop"
outdir  <- file.path(root, "A&D revision 2/04_Supporting_Analyses/outputs")
cache   <- file.path(outdir, "cache")
pub_csv <- file.path(root, "A&D revision/mixomics/Figure5_Systemic_Decoupling/Fig5D_LASSO_Peak_to_Gene_Edges.csv")

load(file.path(cache, "X_blocks.rds"))          # X, Y, vst_atac_all, vst_rna_all
pub <- read.csv(pub_csv, stringsAsFactors = FALSE)

## ---------------------------------------------------------------------------
## 1. Reconstruct the predictor pool exactly as named in the published table
## ---------------------------------------------------------------------------
ann <- read.csv(file.path(root, "A&D revision/mixomics/DIABLO_30_30_ATAC_Annotated_new.csv"),
                stringsAsFactors = FALSE)
el <- dplyr::case_when(
  grepl("Promoter", ann$annotation, ignore.case = TRUE) ~ "Promoter",
  grepl("Distal",   ann$annotation, ignore.case = TRUE) ~ "Distal",
  grepl("Intron",   ann$annotation, ignore.case = TRUE) ~ "Intron",
  grepl("Exon",     ann$annotation, ignore.case = TRUE) ~ "Exon",
  TRUE ~ "Reg")
ann$pretty <- make.unique(paste0(ann$gene_name, "_", el))
pretty2id  <- setNames(ann$Peak_ID, ann$pretty)

feat_names <- unique(pub$Predictive_Peak)
feat_ids   <- ifelse(feat_names %in% names(pretty2id), pretty2id[feat_names], feat_names)

cat("published predictors:", length(feat_names), "-> resolved peak IDs:", length(feat_ids), "\n")
cat("present in the full VST ATAC matrix:", sum(feat_ids %in% rownames(vst_atac_all)), "\n")
cat("present in the top-15,000 block   :", sum(feat_ids %in% colnames(X$ATAC)), "\n")

## ATAC predictor matrix (features × samples), full VST matrix so that every
## published predictor is available
keep <- feat_ids[feat_ids %in% rownames(vst_atac_all)]
Xatac <- t(vst_atac_all[keep, , drop = FALSE])
colnames(Xatac) <- feat_names[match(keep, feat_ids)]
Xatac <- scale(Xatac)

## target transcripts, as in the published table
targets <- unique(pub$Target_Gene)
targets <- targets[targets %in% colnames(X$RNA)]
Yrna <- X$RNA[, targets, drop = FALSE]
cat("target transcripts used:", length(targets), "\n")

## ---------------------------------------------------------------------------
## 2. Fit one LASSO per transcript, lambda by leave-one-out CV
## ---------------------------------------------------------------------------
fit_one <- function(x, y, idx = NULL, nfolds = 16) {
  if (!is.null(idx)) { x <- x[idx, , drop = FALSE]; y <- y[idx] }
  cv <- cv.glmnet(x, y, family = "gaussian", alpha = 1, standardize = FALSE,
                  nfolds = min(nfolds, nrow(x)), grouped = FALSE)
  list(coef = as.matrix(coef(cv, s = "lambda.min"))[-1, 1], lambda = cv$lambda.min)
}

edges <- list()
for (g in targets) {
  f <- fit_one(Xatac, Yrna[, g])
  nz <- which(f$coef != 0)
  if (!length(nz)) next
  edges[[g]] <- data.frame(Target_Gene = g,
                           Predictive_Peak = colnames(Xatac)[nz],
                           Coefficient = as.numeric(f$coef[nz]),
                           Lambda_min = f$lambda)
}
edges <- bind_rows(edges)
cat("rebuilt edges:", nrow(edges), "across", n_distinct(edges$Target_Gene),
    "transcripts and", n_distinct(edges$Predictive_Peak), "peaks\n")

## ---------------------------------------------------------------------------
## 3. Stability of every rebuilt edge (100 subsamples of 12 animals)
## ---------------------------------------------------------------------------
set.seed(4)
B <- 100
subs <- replicate(B, sample(nrow(Xatac), 12, replace = FALSE), simplify = FALSE)
freq <- matrix(0, nrow = ncol(Xatac), ncol = length(targets),
               dimnames = list(colnames(Xatac), targets))
for (b in seq_len(B)) {
  idx <- subs[[b]]
  for (g in targets) {
    f <- try(fit_one(Xatac, Yrna[, g], idx = idx, nfolds = 6), silent = TRUE)
    if (inherits(f, "try-error")) next
    nz <- names(f$coef)[f$coef != 0]
    if (length(nz)) freq[nz, g] <- freq[nz, g] + 1
  }
}
freq <- freq / B
edges$Selection_frequency <- mapply(function(p, g) freq[p, g],
                                    edges$Predictive_Peak, edges$Target_Gene)
edges <- edges %>% arrange(desc(abs(Coefficient)))
write.csv(edges, file.path(outdir, "TableS_LASSO_Rebuild_Edges.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 4. Overlap with the published network
## ---------------------------------------------------------------------------
key <- function(d) paste(d$Target_Gene, d$Predictive_Peak, sep = "|")
pub_k <- key(pub); new_k <- key(edges)
overlap <- length(intersect(pub_k, new_k))

summ <- data.frame(
  Quantity = c("Published edges", "Published target transcripts", "Published predictive peaks",
               "Rebuilt edges", "Rebuilt target transcripts", "Rebuilt predictive peaks",
               "Edges shared with published table",
               "Rebuilt edges with stability >= 0.8",
               "Rebuilt edges with stability >= 0.8 that are also published"),
  Value = c(nrow(pub), n_distinct(pub$Target_Gene), n_distinct(pub$Predictive_Peak),
            nrow(edges), n_distinct(edges$Target_Gene), n_distinct(edges$Predictive_Peak),
            overlap,
            sum(edges$Selection_frequency >= 0.8),
            sum(edges$Selection_frequency >= 0.8 & new_k %in% pub_k))
)
write.csv(summ, file.path(outdir, "TableS_LASSO_Rebuild_Summary.csv"), row.names = FALSE)
print(summ)

## the specific edge drawn in Figure 5e
cat("\nTsc22d3 ~ Ttyh1_Intron (Figure 5e annotation):\n")
print(edges[edges$Target_Gene == "Tsc22d3" & edges$Predictive_Peak == "Ttyh1_Intron", ])
cat("published value: 0.521154\n")

cat("\nDONE 06\n")
