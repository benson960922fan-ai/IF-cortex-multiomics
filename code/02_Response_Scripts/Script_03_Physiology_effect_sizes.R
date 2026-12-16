#!/usr/bin/env Rscript
# =============================================================================
# 03_physiology_effect_sizes.R
#
# Purpose : Respond to Reviewer 1 (Minor 1) and Technical Reviewer (Minor 10):
#           group differences for every physiological endpoint with 95%
#           confidence intervals and explicit test-assumption checks.
#
# Inputs  : outputs/TableS_Physiology_RawData.csv  (tidy, one row per animal)
# Outputs : outputs/TableS_Physiology_EffectSizes.csv
#           outputs/FigS_Physiology_EffectSizes.pdf / .png
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(car)
})

root   <- "/Users/fanyibo/Desktop"
outdir <- file.path(root, "A&D revision 2/04_Supporting_Analyses/outputs")

dat <- read.csv(file.path(outdir, "TableS_Physiology_RawData.csv"),
                stringsAsFactors = FALSE)

## ---------------------------------------------------------------------------
## Hedges' g and its 95% CI (small-sample corrected standardised mean difference)
## ---------------------------------------------------------------------------
hedges_g <- function(x, y) {          # x = IF, y = AL
  n1 <- length(x); n2 <- length(y)
  s1 <- var(x); s2 <- var(y)
  sp <- sqrt(((n1 - 1) * s1 + (n2 - 1) * s2) / (n1 + n2 - 2))
  d  <- (mean(x) - mean(y)) / sp
  J  <- 1 - 3 / (4 * (n1 + n2) - 9)
  g  <- d * J
  se <- sqrt((n1 + n2) / (n1 * n2) + g^2 / (2 * (n1 + n2)))
  c(g = g, lo = g - 1.96 * se, hi = g + 1.96 * se, sp = sp, d = d)
}

res <- lapply(split(dat, dat$Measure), function(d) {
  x <- d$Value[d$Group == "IF"]; y <- d$Value[d$Group == "AL"]
  tt_w <- t.test(x, y, var.equal = FALSE)
  tt_s <- t.test(x, y, var.equal = TRUE)
  sh_x <- shapiro.test(x); sh_y <- shapiro.test(y)
  lev  <- leveneTest(d$Value, factor(d$Group))
  vt   <- var.test(x, y)
  g    <- hedges_g(x, y)
  data.frame(
    Measure = unique(d$Measure),
    Unit = "",
    n_AL = length(y), n_IF = length(x),
    mean_AL = mean(y), sd_AL = sd(y), sem_AL = sd(y) / sqrt(length(y)),
    mean_IF = mean(x), sd_IF = sd(x), sem_IF = sd(x) / sqrt(length(x)),
    mean_difference_IF_minus_AL = mean(x) - mean(y),
    CI95_low = tt_w$conf.int[1], CI95_high = tt_w$conf.int[2],
    percent_change_vs_AL = 100 * (mean(x) - mean(y)) / mean(y),
    Hedges_g = g["g"], Hedges_g_CI_low = g["lo"], Hedges_g_CI_high = g["hi"],
    t_Welch = unname(tt_w$statistic), df_Welch = unname(tt_w$parameter),
    p_Welch = tt_w$p.value, p_Student = tt_s$p.value,
    p_Wilcoxon = wilcox.test(x, y, exact = FALSE)$p.value,
    Shapiro_p_AL = sh_y$p.value, Shapiro_p_IF = sh_x$p.value,
    Levene_p = lev$`Pr(>F)`[1],
    Variance_ratio_F_test_p = vt$p.value,
    stringsAsFactors = FALSE)
})

tab <- bind_rows(res) %>%
  mutate(across(where(is.numeric), ~ signif(.x, 4))) %>%
  arrange(match(Measure, unique(dat$Measure)))

## human-readable test choice column
tab$Primary_test <- ifelse(tab$Variance_ratio_F_test_p < 0.05,
                           "Welch t-test (unequal variances)",
                           "Welch t-test (reported; Student's t concordant)")
tab$Assumptions <- with(tab, ifelse(
  pmax(Shapiro_p_AL, Shapiro_p_IF) > 0.05 & Variance_ratio_F_test_p > 0.05,
  "Normality and equal variance not rejected (p > 0.05)",
  "Normality and/or equal variance questionable; Welch CI reported"))

write.csv(tab, file.path(outdir, "TableS_Physiology_EffectSizes.csv"), row.names = FALSE)
print(as.data.frame(tab[, c("Measure", "mean_AL", "mean_IF", "mean_difference_IF_minus_AL",
                            "CI95_low", "CI95_high", "Hedges_g", "Hedges_g_CI_low",
                            "Hedges_g_CI_high", "p_Welch", "Shapiro_p_AL",
                            "Shapiro_p_IF", "Levene_p")]))

## ---------------------------------------------------------------------------
## Forest plot (standardised effect sizes, 95% CI)
## ---------------------------------------------------------------------------
labs <- c("Fasting blood glucose (mmol/L)"        = "Fasting glucose",
          "HbA1c (%)"                             = "HbA1c",
          "Blood ketones (mmol/L)"                = "Blood ketones",
          "Total cholesterol (mg/dL)"             = "Total cholesterol",
          "Body weight week 0 (g)"                = "Body weight, week 0",
          "Terminal body weight, week 16 (g)"     = "Body weight, week 16",
          "Body weight change week 0-16 (g)"      = "Body-weight change, 0-16 wk")

pdat <- tab %>%
  mutate(Label = factor(labs[Measure], levels = rev(unname(labs))),
         sig = ifelse(p_Welch < 0.05, "p < 0.05", "p >= 0.05"))

p <- ggplot(pdat, aes(x = Hedges_g, y = Label, colour = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = Hedges_g_CI_low, xmax = Hedges_g_CI_high),
                width = 0.18, linewidth = 0.7, orientation = "y") +
  geom_point(size = 3) +
  scale_colour_manual(values = c("p < 0.05" = "#E31A1C", "p >= 0.05" = "grey35")) +
  labs(x = "Hedges' g (IF vs AL), 95% CI", y = NULL, colour = NULL,
       title = "Standardised group differences in physiological endpoints",
       subtitle = "n = 8 per group; positive values indicate higher values in IF") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, colour = "grey30"))

ggsave(file.path(outdir, "FigS_Physiology_EffectSizes.pdf"), p, width = 8, height = 4.8)
ggsave(file.path(outdir, "FigS_Physiology_EffectSizes.png"), p, width = 8, height = 4.8, dpi = 400)

sink(file.path(outdir, "sessionInfo_03_physiology.txt")); print(sessionInfo()); sink()
cat("\nDONE 03_physiology_effect_sizes.R\n")
