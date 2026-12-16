#!/usr/bin/env Rscript
# =============================================================================
# 05_diablo_submitted_model_stability.R
#
# Purpose : the paper's Figure 5 network is built on the fixed keepX = 30/30
#           model. This script repeats the stability and group-adjustment
#           analyses for that exact configuration, so that the published feature
#           set (rather than only the cross-validated one) is characterised.
#
# Outputs : outputs/TableS_DIABLO_Stability_keepX30.csv
#           outputs/TableS_DIABLO_GroupAdjusted_keepX30.csv
# =============================================================================

suppressPackageStartupMessages({
  library(mixOmics); library(dplyr); library(tidyr)
})

root   <- "/Users/fanyibo/Desktop"
outdir <- file.path(root, "A&D revision 2/04_Supporting_Analyses/outputs")
cache  <- file.path(outdir, "cache")

load(file.path(cache, "X_blocks.rds"))
design <- matrix(0.1, 2, 2, dimnames = list(names(X), names(X))); diag(design) <- 0
keepX30 <- list(RNA = c(30, 30), ATAC = c(30, 30))

set.seed(2026)
m30 <- block.splsda(X = X, Y = Y, ncomp = 2, keepX = keepX30, design = design)
R30 <- cor(m30$variates$RNA[, 1], m30$variates$ATAC[, 1])

## --- stability of the published model -------------------------------------
B <- 100
n <- nrow(X$RNA)
rna_sel  <- matrix(0, B, ncol(X$RNA),  dimnames = list(NULL, colnames(X$RNA)))
atac_sel <- matrix(0, B, ncol(X$ATAC), dimnames = list(NULL, colnames(X$ATAC)))
for (b in seq_len(B)) {
  idx <- sample(seq_len(n), size = floor(0.8 * n))
  Xb  <- lapply(X, function(z) z[idx, , drop = FALSE])
  mb  <- try(block.splsda(X = Xb, Y = Y[idx], ncomp = 2, keepX = keepX30,
                          design = design), silent = TRUE)
  if (inherits(mb, "try-error")) next
  rna_sel[b, selectVar(mb, comp = 1)$RNA$name]  <- 1
  atac_sel[b, selectVar(mb, comp = 1)$ATAC$name] <- 1
}
freq_rna  <- colMeans(rna_sel); freq_atac <- colMeans(atac_sel)

stab <- bind_rows(
  data.frame(Block = "RNA",  Feature = names(freq_rna),
             Selection_frequency = round(freq_rna, 3)),
  data.frame(Block = "ATAC", Feature = names(freq_atac),
             Selection_frequency = round(freq_atac, 3))
) %>% arrange(Block, desc(Selection_frequency))
write.csv(stab, file.path(outdir, "TableS_DIABLO_Stability_keepX30.csv"), row.names = FALSE)

## --- group-adjusted sensitivity for the published model -------------------
center_within_group <- function(M, g) {
  out <- M
  for (lv in levels(g)) {
    i <- which(g == lv)
    out[i, ] <- sweep(M[i, , drop = FALSE], 2, colMeans(M[i, , drop = FALSE]), "-")
  }
  out
}
Xc <- list(RNA = center_within_group(X$RNA, Y), ATAC = center_within_group(X$ATAC, Y))
m30c <- block.splsda(X = Xc, Y = Y, ncomp = 2, keepX = keepX30, design = design)
R30c <- cor(m30c$variates$RNA[, 1], m30c$variates$ATAC[, 1])

perf30c <- perf(m30c, validation = "Mfold", folds = 5, nrepeat = 10,
                progressBar = FALSE, dist = "max.dist")
ber30c <- as.numeric(perf30c$WeightedVote.error.rate$max.dist["Overall.BER", ])

ga <- data.frame(
  Model = c("Published keepX 30/30, full data",
            "Published keepX 30/30, within-group centred",
            "Published keepX 30/30, within-group centred (CV BER)"),
  Value = c(round(R30, 4), round(R30c, 4), paste(round(ber30c, 3), collapse = " / "))
)
write.csv(ga, file.path(outdir, "TableS_DIABLO_GroupAdjusted_keepX30.csv"), row.names = FALSE)

cat("keepX 30/30: R =", round(R30, 4), "| after centring R =", round(R30c, 4),
    "| CV BER =", round(ber30c, 3), "\n")
cat("Stable features (>=0.8): RNA", sum(freq_rna >= 0.8), "of", length(freq_rna),
    "; ATAC", sum(freq_atac >= 0.8), "of", length(freq_atac), "\n")
print(head(stab, 20))
cat("\nDONE 05\n")
