#!/usr/bin/env Rscript
# Reproduces the counts quoted in the response for comment 1.9.
# Input: the released differential-accessibility table (8,268 rows).

dar <- read.csv("data/Cortex_Consensus_DARs_FDR0.05_FC0.26.csv", check.names = FALSE)

rule <- function(label, mask) {
  s <- dar[dar$FDR < 0.05 & mask, ]
  cat(sprintf("%-42s %5d  (%d up / %d down)\n", label, nrow(s),
              sum(s$Fold > 0), sum(s$Fold < 0)))
}

cat("rows in table:", nrow(dar), "\n\n")
rule("|log2FC| >= 0.26   (applied)",      abs(dar$Fold) >= 0.26)
rule("|log2FC| >  0.263  (unrounded)",    abs(dar$Fold) >  log2(1.2))
cat("\nlog2(1.2) =", round(log2(1.2), 4), "\n")

b <- dar[dar$FDR < 0.05 & abs(dar$Fold) > 0.26 & abs(dar$Fold) <= log2(1.2), ]
cat("\nboundary regions (retained by >=0.26, excluded by >0.263):", nrow(b), "\n")
print(b[, c("seqnames", "start", "end", "Fold", "FDR")])
