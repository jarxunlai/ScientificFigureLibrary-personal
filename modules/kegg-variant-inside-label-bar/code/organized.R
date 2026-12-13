# =============================================================================
# KEGG 柱内通路名富集条形图（整合暖色无框图例版、蓝黄红黑字版、蓝黄红高显著白字版三套样式）
# 将冗长的通路名称直接排入水平条形柱内部，大幅节省左侧纵轴留白，适合论文窄栏排版
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(ragg)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/")) else normalizePath(getwd(), winslash = "/")
root <- if (basename(script_dir) == "code") dirname(script_dir) else script_dir
out_dir <- file.path(root, "output", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
plot_font_family <- "Arial"

dt <- as.data.frame(read_csv(file.path(root, "data/kegg_top15.csv"), show_col_types = FALSE))
dt$Description <- factor(dt$Description, levels = rev(dt$Description))
n_rows <- nrow(dt)

# ---- 样式一（主预览）：黄-橙-红暖色渐变 + 深色柱自动反白字 + 内嵌竖向色标 ----
n_white_warm <- min(7L, n_rows)
p_warm <- ggplot(dt, aes(x = -log10(p.adjust), y = Description, fill = -log10(p.adjust))) +
  scale_fill_gradientn(values = seq(0, 1, 0.1), colours = c("#ffe10f", "#fdae61", "#ee561a", "#d73027", "#dc0224"), name = "-log10(p.adjust)") +
  geom_bar(stat = "identity", width = 0.8, alpha = 0.9) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "", y = "", title = "") +
  geom_text(size = 4.3, aes(x = 0.05, label = Description), hjust = 0, family = plot_font_family,
            color = c(rep("white", n_white_warm), rep("black", n_rows - n_white_warm))) +
  theme_void(base_family = plot_font_family) +
  theme(
    legend.title = element_text(size = 13, angle = 90),
    legend.text = element_text(size = 11),
    legend.title.position = "left",
    legend.position = c(0.90, 0.15),
    plot.margin = margin(t = 5.5, r = 10, l = 5.5, b = 5.5)
  )

ggsave(file.path(out_dir, "kegg_inside_warm_gradient.png"), p_warm, width = 7.2, height = 6.2, dpi = 300, bg = "white", device = ragg::agg_png)

# ---- 样式二 & 三：蓝-黄-红发散渐变（可选全黑字或前 3 高显著深红柱白字） ------
diverging_cols <- c("#4575b4", "#abd9e9", "#e0f3f8", "#ffffbf", "#fdae61", "#d73027", "#800026")
for (label_mode in c("all_black", "top3_white")) {
  n_white <- if (label_mode == "top3_white") min(3L, n_rows) else 0L
  txt_cols <- c(rep("white", n_white), rep("black", n_rows - n_white))
  p_div <- ggplot(dt, aes(x = -log10(p.adjust), y = Description, fill = -log10(p.adjust))) +
    scale_fill_gradientn(values = seq(0, 1, 0.1), colours = diverging_cols) +
    geom_bar(stat = "identity", width = 0.7, alpha = 0.82) +
    scale_x_continuous(expand = c(0, 0)) +
    labs(x = "-Log10(p.adjust)", y = "", title = "KEGG Pathway enrichment") +
    geom_text(size = 4.3, aes(x = 0.05, label = Description), hjust = 0, family = plot_font_family, color = txt_cols) +
    theme_classic(base_family = plot_font_family) +
    theme(
      axis.title = element_text(size = 13), axis.text = element_text(size = 11),
      axis.text.y = element_blank(), axis.ticks.length.y = unit(0, "cm"),
      plot.title = element_text(size = 13, hjust = 0.5, face = "bold"),
      legend.position = "none", plot.margin = margin(t = 5.5, r = 10, l = 5.5, b = 5.5)
    )
  ggsave(file.path(out_dir, paste0("kegg_inside_diverging_", label_mode, ".png")), p_div, width = 7.2, height = 6.2, dpi = 300, bg = "white", device = ragg::agg_png)
}
message("wrote all 3 KEGG inside-label bar variants")
