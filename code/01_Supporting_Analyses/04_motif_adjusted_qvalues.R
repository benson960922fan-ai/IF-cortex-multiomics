#!/usr/bin/env Rscript
# =============================================================================
# 04_motif_adjusted_qvalues.R
#
# Purpose : Reviewer 1 (Minor 2) - replace nominal motif P-values with
#           multiplicity-adjusted results and define the matched background.
#
# Inputs  : ATAC_Motif_Analysis/Cortex_FDR_UP/knownResults.txt
#           ATAC_Motif_Analysis/Cortex_FDR_DOWN/knownResults.txt
# Outputs : outputs/TableS_Motif_HOMER_AdjustedQ.csv
#           outputs/FigS_Motif_AdjustedQ.pdf / .png
#
# Background definition (HOMER default, recorded in motifFindingParameters.txt):
#   findMotifsGenome.pl <bed> genome.fa <out> -size 200 -mask
#   -> target sequences are the central 200 bp of each DAR; repeats are
#      soft-masked (-mask); the background is a set of random genomic sequences
#      drawn from the same custom assembly and frequency-matched to the target
#      set for GC content (HOMER default; no explicit -bg file was supplied).
#   -> P-values are binomial; q-values are Benjamini-Hochberg across all motifs
#      tested in that run.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(stringr); library(tidyr); library(readr)
})

root   <- "/Users/fanyibo/Desktop"
outdir <- file.path(root, "A&D revision 2/04_Supporting_Analyses/outputs")
motif_dir <- file.path(root, "ATAC_Motif_Analysis")

read_homer <- function(path, set) {
  d <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  # last column repeats the percentage; drop it
  d <- d[, 1:9]
  names(d) <- c("Motif_name", "Consensus", "P_value", "LogP", "Q_value",
                "Target_with_motif", "Target_percent", "Background_with_motif",
                "Background_percent")
  d$Set <- set
  d
}

up   <- read_homer(file.path(motif_dir, "Cortex_FDR_UP/knownResults.txt"),   "Opening DARs")
down <- read_homer(file.path(motif_dir, "Cortex_FDR_DOWN/knownResults.txt"), "Closing DARs")

clean_name <- function(x) {
  x <- sub("/Homer$", "", x)
  first <- str_split_fixed(x, "/", 2)[, 1]
  sub("\\(.*$", "", first)     # drop the family suffix, e.g. CTCF(Zf) -> CTCF
}

# target / background denominators reported by HOMER
n_target <- c("Opening DARs" = 7775, "Closing DARs" = 482)
n_bg     <- c("Opening DARs" = 70724, "Closing DARs" = 98202)

tab <- bind_rows(up, down) %>%
  mutate(
    Motif = clean_name(Motif_name),
    Family_or_source = str_split_fixed(sub("/Homer$", "", Motif_name), "/", 3)[, 2],
    Target_percent = parse_number(as.character(Target_percent)),
    Background_percent = parse_number(as.character(Background_percent)),
    Fold_enrichment = round(Target_percent / Background_percent, 2),
    Q_value = as.numeric(Q_value),
    P_value = as.numeric(P_value),
    n_target_sequences = n_target[Set],
    n_background_sequences = n_bg[Set],
    Rank = ave(seq_len(n()), Set, FUN = seq_along)
  ) %>%
  arrange(Set, Rank) %>%
  mutate(Displayed_in_Figure3 = NA)   # filled below

displayed_up <- c("CTCF", "BORIS", "ETS", "NRF1", "NFY", "Sp1", "ELF1", "Elk1",
                  "Elk4", "GABPA", "KLF17", "Fli1", "KLF1", "Klf15", "Sp5")
displayed_down <- c("T1ISRE", "CBF3", "CBF2", "AT1G77200", "PGR", "Gli2", "TEAD2",
                    "Mesp1", "TEAD4", "PRDM1", "NFY", "NFAT", "ZNF711",
                    "AT5G02460", "LBD18")

tab$Displayed_in_Figure3 <- ifelse(
  (tab$Set == "Opening DARs" & tab$Motif %in% displayed_up) |
  (tab$Set == "Closing DARs" & tab$Motif %in% displayed_down), "Yes", "No")

write.csv(tab, file.path(outdir, "TableS_Motif_HOMER_AdjustedQ.csv"), row.names = FALSE)

cat("Opening DARs: motifs tested =", nrow(up),
    "; displayed motifs with q < 0.05 =",
    sum(tab$Set == "Opening DARs" & tab$Displayed_in_Figure3 == "Yes" & tab$Q_value < 0.05), "\n")
cat("Closing DARs: motifs tested =", nrow(down),
    "; displayed motifs with q < 0.05 =",
    sum(tab$Set == "Closing DARs" & tab$Displayed_in_Figure3 == "Yes" & tab$Q_value < 0.05), "\n")

## figure: top 15 per set, coloured by BH-adjusted q
plot_dat <- tab %>% group_by(Set) %>% slice_min(order_by = Q_value, n = 15, with_ties = FALSE) %>%
  ungroup()
plot_dat$y_order <- with(plot_dat, ave(Fold_enrichment, Set, FUN = function(z) rank(z)))
plot_dat$q_col   <- pmin(-log10(pmax(plot_dat$Q_value, 1e-20)), 20)
plot_dat$q_label <- ifelse(plot_dat$Q_value < 1e-300, "q < 1e-300",
                           sprintf("q = %.1e", plot_dat$Q_value))

p <- ggplot(plot_dat, aes(x = Fold_enrichment, y = reorder(Motif, y_order))) +
  geom_segment(aes(x = 0, xend = Fold_enrichment, yend = reorder(Motif, y_order)),
               colour = "grey75") +
  geom_point(aes(size = Target_percent, colour = q_col)) +
  geom_text(aes(label = q_label), hjust = -0.2, size = 2.3, colour = "grey20") +
  facet_wrap(~ Set, scales = "free", ncol = 2) +
  scale_colour_gradient(low = "#4575B4", high = "#B2182B",
                        name = expression(-log[10]~italic(q)[BH]~"(capped at 20)")) +
  scale_size_continuous(name = "% target sequences", range = c(0.8, 4.5)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +
  labs(x = "Fold enrichment (target % / background %)", y = NULL,
       title = "Motif enrichment in cortical DARs (Benjamini-Hochberg adjusted)",
       subtitle = "HOMER known-motif analysis, 200-bp windows, GC-matched genomic background") +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, colour = "grey30"))

ggsave(file.path(outdir, "FigS_Motif_AdjustedQ.pdf"), p, width = 11, height = 5.2)
ggsave(file.path(outdir, "FigS_Motif_AdjustedQ.png"), p, width = 11, height = 5.2, dpi = 400)

sink(file.path(outdir, "sessionInfo_04_motif.txt")); print(sessionInfo()); sink()
cat("\nDONE 04_motif_adjusted_qvalues.R\n")
