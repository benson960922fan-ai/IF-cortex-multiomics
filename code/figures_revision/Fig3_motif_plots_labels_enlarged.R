# =========================================================
# HOMER motif 图（棒棒糖 / 散点 / 气泡）—— q 值版
#
# 相对原脚本的改动：
#   1. 颜色由名义 P 值改为 Benjamini–Hochberg 校正 q 值。
#   2. 不在 HOMER 输出的 q 列上直接作图：该列只有 4 位小数，
#      q < 5e-5 一律打印成 0.0000，前 15 名几乎全部落在 0.0000。
#      改为从 Log P-value 在对数空间重算 BH：
#        -log10(q_i) = -log10(p_i) + log10(rank_i) - log10(m)
#      并对 q 施加单调性约束（cummin）。
#   3. 颜色梯度改为 256 级连续插值，并用 guide_colourbar(nbin = 300)
#      让色条本身也平滑；limits 取数据范围，保证整条梯度被用满。
#   4. 额外导出每张图展示的 15 个 motif（P、q、target%、bg%、fold），
#      可直接作为补充表。
#
# 排序不变：BH 是单调变换，前 15 名 motif 与按 P 排序完全一致。
#
# 运行方式：在本脚本所在目录（Homer/）执行
#   Rscript HOMER_motif_plots_qvalue.R
# =========================================================
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
})

IN_UP   <- "/Users/fanyibo/Desktop/publications /Ageing & Disease/old files a&d/A&D revision/for comment5&1 DARs_Annotation/comment5/HOMER_Cortex_UP_Results/knownResults.txt"
IN_DOWN <- "/Users/fanyibo/Desktop/publications /Ageing & Disease/old files a&d/A&D revision/for comment5&1 DARs_Annotation/comment5/HOMER_Cortex_DOWN_Results/knownResults.txt"

## ---------------------------------------------------------------------------
## 读取 + 重算 BH q
## ---------------------------------------------------------------------------
load_homer <- function(path) {
  df <- read.delim(path, sep = "\t", header = TRUE, check.names = FALSE)
  names(df)[1]  <- "Motif_Name"
  names(df)[3]  <- "P_printed"
  names(df)[4]  <- "Log_P"
  names(df)[5]  <- "Q_printed"
  names(df)[7]  <- "Target_Pct"
  names(df)[9]  <- "Bg_Pct"

  m <- nrow(df)
  df <- df %>%
    mutate(
      TF_Name         = sub("\\(.*", "", Motif_Name),
      Target_Pct_Num  = as.numeric(sub("%", "", Target_Pct)),
      Bg_Pct_Num      = as.numeric(sub("%", "", Bg_Pct)),
      Fold_Enrichment = Target_Pct_Num / Bg_Pct_Num,
      MinusLog10P     = -as.numeric(Log_P) / log(10)
    )

  o <- order(df$MinusLog10P, decreasing = TRUE)
  q <- df$MinusLog10P[o] + log10(seq_len(m)) - log10(m)
  q <- cummin(q)

  df$MinusLog10Q    <- NA_real_
  df$MinusLog10Q[o] <- q
  df$Q_recalc       <- 10^(-df$MinusLog10Q)

  df %>% arrange(desc(MinusLog10Q))
}

## 取每个 TF 的最显著一条，保留前 n 个
top_tfs <- function(df, n = 15) {
  df %>% distinct(TF_Name, .keep_all = TRUE) %>% head(n)
}

## 平滑渐变：把 3–5 个锚点色插值成 256 级
smooth_pal <- function(anchors, n = 256) colorRampPalette(anchors)(n)

## 统一的平滑色条
q_colourbar <- guide_colourbar(nbin = 300, ticks.colour = "white",
                               frame.colour = "grey30", barwidth = 1.1,
                               barheight = 5)

## 颜色范围：数据极偏（如 UP 组 CTCF 的 -log10(q) 接近 1000，
## 而多数 motif 在 200–300），若直接用全距，多数点会挤在色标最浅端。
## 这里按"让前若干个极值饱和"的方式设上限，并在图例中标明上限。
q_limits <- function(values) {
  v <- values[is.finite(values)]
  lo <- min(v)
  hi <- if (length(v) <= 30) {
    unname(quantile(v, 0.85))          # 约第 3 大的值
  } else {
    unname(quantile(v, 0.99))
  }
  if (!is.finite(hi) || hi <= lo) hi <- max(v)
  c(lo, hi)
}

q_scale <- function(anchors, values) {
  lim <- q_limits(values)
  scale_color_gradientn(
    colours = smooth_pal(anchors),
    name    = sprintf("-log10 adjusted q (capped at %.0f)", lim[2]),
    limits  = lim,
    oob     = scales::squish,
    guide   = q_colourbar
  )
}

## ---------------------------------------------------------------------------
## ① 棒棒糖图
## ---------------------------------------------------------------------------
plot_lollipop <- function(df, title, anchors, out_pdf) {
  d <- top_tfs(df)
  d$TF_Name <- factor(d$TF_Name, levels = d$TF_Name[order(d$Fold_Enrichment)])

  p <- ggplot(d, aes(x = Fold_Enrichment, y = TF_Name)) +
    geom_segment(aes(x = 0, xend = Fold_Enrichment, y = TF_Name, yend = TF_Name),
                 color = "grey65", linewidth = 1.2) +
    geom_point(aes(size = Target_Pct_Num, color = MinusLog10Q), alpha = 0.95) +
    q_scale(anchors, d$MinusLog10Q) +
    scale_size_continuous(name = "% Target Sequences", range = c(4, 10)) +
    theme_bw() +
    labs(title = title, x = "Fold Enrichment (Target % / Background %)", y = "") +
    theme(axis.text.y  = element_text(size = 20, face = "bold", color = "black"),
          axis.text.x  = element_text(size = 17, color = "black"),
          axis.title.x = element_text(size = 18, face = "bold", margin = margin(t = 10)),
          plot.title   = element_text(size = 15, face = "bold", hjust = 0.5),
          legend.text  = element_text(size = 14),
          legend.title = element_text(size = 14, face = "bold"),
          legend.position = "right",
          panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank())
  ggsave(out_pdf, p, width = 8, height = 6, dpi = 300)
  cat("✅", out_pdf, "\n")
  d
}

## ---------------------------------------------------------------------------
## ② 散点图（Target % vs Background %）
## ---------------------------------------------------------------------------
plot_scatter <- function(df, title, anchors, out_pdf) {
  d   <- df %>% distinct(TF_Name, .keep_all = TRUE)
  top <- head(d, 15)
  mx  <- max(d$Bg_Pct_Num, d$Target_Pct_Num) + 5

  p <- ggplot(d, aes(x = Bg_Pct_Num, y = Target_Pct_Num)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "grey60", linewidth = 1) +
    geom_point(aes(color = MinusLog10Q), size = 1.4, alpha = 0.9) +
    q_scale(anchors, d$MinusLog10Q) +
    geom_label_repel(data = top, aes(label = TF_Name),
                     size = 2.4, fontface = "bold", color = "black",
                     fill = alpha("white", 0.85),
                     box.padding = 0.8, point.padding = 0.5,
                     segment.color = "black", segment.size = 0.5,
                     max.overlaps = Inf) +
    theme_bw() +
    labs(title = title, subtitle = NULL,
         x = "% of Background Sequences with Motif",
         y = "% of Target Sequences with Motif") +
    theme(axis.text  = element_text(size = 11, color = "black"),
          axis.title = element_text(size = 12, face = "bold"),
          plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
          plot.title.position = "plot",
          legend.title = element_text(size = 10, face = "bold"),
          legend.position = "right",
          plot.margin = margin(8, 12, 8, 8)) +
    coord_fixed(ratio = 1, xlim = c(0, mx), ylim = c(0, mx))
  ggsave(out_pdf, p, width = 9, height = 8, dpi = 300)
  cat("✅", out_pdf, "\n")
  invisible(d)
}

## ---------------------------------------------------------------------------
## ③ 气泡图
## ---------------------------------------------------------------------------
plot_bubble <- function(df, title, anchors, out_pdf) {
  d <- top_tfs(df)
  d$TF_Name <- factor(d$TF_Name, levels = rev(d$TF_Name))

  p <- ggplot(d, aes(x = Fold_Enrichment, y = TF_Name)) +
    geom_point(aes(size = Target_Pct_Num, color = MinusLog10Q)) +
    q_scale(anchors, d$MinusLog10Q) +
    scale_size_continuous(name = "% Target Sequences", range = c(3, 9)) +
    theme_bw() +
    labs(title = title, x = "Fold Enrichment (Target % / Background %)", y = "") +
    theme(axis.text.y  = element_text(size = 12, face = "bold", color = "black"),
          axis.text.x  = element_text(size = 10, color = "black"),
          axis.title.x = element_text(size = 12, face = "bold", margin = margin(t = 10)),
          plot.title   = element_text(size = 14, face = "bold", hjust = 0.5),
          legend.title = element_text(size = 10, face = "bold"),
          legend.text  = element_text(size = 9))
  ggsave(out_pdf, p, width = 8, height = 6, dpi = 300)
  cat("✅", out_pdf, "\n")
  d
}

## ---------------------------------------------------------------------------
## 执行
## ---------------------------------------------------------------------------
up   <- load_homer(IN_UP)
down <- load_homer(IN_DOWN)

red_anchors  <- c("grey85", "#fdae61", "#e31a1c", "#bd0026", "#49006a")
blue_anchors <- c("grey85", "#74add1", "#4575b4", "#313695", "#081d58")

cat("\n—— 棒棒糖图 ——\n")
t_up   <- plot_lollipop(up,   "Motif Enrichment: Cortex UP DARs (Chromatin Opening)",
                        red_anchors,  "UP_Lollipop_qvalue.pdf")
t_down <- plot_lollipop(down, "Motif Enrichment: Cortex DOWN DARs (Chromatin Closing)",
                        blue_anchors, "DOWN_Lollipop_qvalue.pdf")

cat("\n—— 散点图 ——\n")
plot_scatter(up,   "Motif Enrichment: Cortex UP DARs (Chromatin Opening)",
             red_anchors,  "UP_Scatter_qvalue.pdf")
plot_scatter(down, "Motif Enrichment: Cortex DOWN DARs (Chromatin Closing)",
             blue_anchors, "DOWN_Scatter_qvalue.pdf")

cat("\n—— 气泡图 ——\n")
plot_bubble(up,   "Top Enriched Motifs in Cortex Up-regulated DARs",
            red_anchors,  "UP_BubblePlot_qvalue.pdf")
plot_bubble(down, "Top Enriched Motifs in Cortex Down-regulated DARs",
            blue_anchors, "DOWN_BubblePlot_qvalue.pdf")

## ---------------------------------------------------------------------------
## 导出展示的 motif（补充表）
## ---------------------------------------------------------------------------
export_tab <- function(d, direction, file) {
  fmt <- function(nl) ifelse(nl > 300, "< 1e-300", formatC(10^(-nl), format = "e", digits = 2))
  out <- d %>%
    transmute(TF_Name, Motif_Name,
              negLog10_P        = round(MinusLog10P, 1),
              negLog10_q_BH     = round(MinusLog10Q, 1),
              P_value           = fmt(MinusLog10P),
              q_value_BH        = fmt(MinusLog10Q),
              q_HOMER_printed   = Q_printed,
              Target_pct        = Target_Pct_Num,
              Background_pct    = Bg_Pct_Num,
              Fold_enrichment   = round(Fold_Enrichment, 2),
              Direction         = direction)
  write.csv(out, file, row.names = FALSE)
  cat("📄", file, "\n")
}
cat("\n—— 导出展示 motif ——\n")
export_tab(t_up,   "UP DARs",   "displayed_motifs_UP_qvalue.csv")
export_tab(t_down, "DOWN DARs", "displayed_motifs_DOWN_qvalue.csv")

cat("\n完成。\n")
