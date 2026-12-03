# 模块：multi-pathway-gsea
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "multi-pathway-gsea")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# ==============================================================================
# 01-multi-pathway-gsea: 多通路 GSEA 富集曲线与分层基因排序条形码图
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ragg)
})

# 1. 解析脚本目录与输入输出路径 ------------------------------------------------
resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(),
                winslash = "/", mustWork = FALSE)
}

script_dir <- resolve_script_dir()
root    <- dirname(script_dir)
data_dir   <- file.path(root, "data")
png_path   <- file.path(output_root, "preview.png")
pdf_path   <- file.path(output_root, "figure.pdf")

# 2. 读取绘图数据 --------------------------------------------------------------
curves_df  <- read_csv(file.path(data_dir, "gsea_curves.csv"), show_col_types = FALSE)
hits_df    <- read_csv(file.path(data_dir, "gsea_hits.csv"), show_col_types = FALSE)
summary_df <- read_csv(file.path(data_dir, "gsea_summary.csv"), show_col_types = FALSE) %>%
  arrange(display_order)

pathway_levels <- summary_df$pathway
pathway_colors <- setNames(summary_df$color, summary_df$pathway)

curves_df <- curves_df %>%
  mutate(pathway = factor(pathway, levels = pathway_levels))

# 3. 构造基因排序条形码轨道坐标 ------------------------------------------------
track_layout <- tibble(
  pathway = factor(pathway_levels, levels = pathway_levels),
  ymin = c(-0.655, -0.805, -0.955, -1.105),
  ymax = c(-0.555, -0.705, -0.855, -1.005)
)

hits_plot_df <- hits_df %>%
  mutate(pathway = factor(pathway, levels = pathway_levels)) %>%
  left_join(track_layout, by = "pathway")

# 4. 绘制左侧主图（富集得分曲线 + 4 条基因命中条形码轨道） ----------------------
# 将参考零线设为完整横跨区域，保持经典 L 型黑色坐标轴并连续延伸至条形码底部
p_main <- ggplot() +
  geom_hline(yintercept = 0, color = "#111111", linewidth = 0.55) +
  geom_line(
    data = curves_df,
    aes(x = rank, y = running_es, color = pathway, group = pathway),
    linewidth = 0.62,
    lineend = "round"
  ) +
  geom_segment(
    data = hits_plot_df,
    aes(x = rank, xend = rank, y = ymin, yend = ymax, color = pathway),
    linewidth = 0.38
  ) +
  scale_color_manual(values = pathway_colors, guide = "none") +
  scale_x_continuous(
    name = "Rank",
    limits = c(-360, 8180),
    breaks = c(0, 2000, 4000, 6000, 8000),
    labels = comma,
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    name = "Enrichment score",
    limits = c(-1.16, 1.04),
    breaks = c(-0.5, 0.0, 0.5, 1.0),
    labels = c("\u22120.5", "0.0", "0.5", "1.0"),
    expand = c(0, 0)
  ) +
  theme_classic(base_size = 13, base_family = "sans") +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    axis.line = element_line(color = "#111111", linewidth = 0.85),
    axis.ticks = element_line(color = "#111111", linewidth = 0.75),
    axis.ticks.length = unit(4.5, "pt"),
    axis.text = element_text(color = "#111111", size = 12.5),
    axis.text.x = element_text(margin = margin(t = 5)),
    axis.text.y = element_text(margin = margin(r = 5)),
    axis.title.x = element_text(color = "#111111", size = 14.5, margin = margin(t = 8)),
    axis.title.y = element_text(color = "#111111", size = 14.5, margin = margin(r = 8)),
    plot.margin = margin(t = 12, r = 4, b = 10, l = 10)
  )

# 5. 构建右侧结构化通路图例卡片面板 --------------------------------------------
# 使用等比例坐标系确保每个色块为严格正方形，并与通路名、统计量行左对齐
format_nes <- function(x) {
  sub("^-", "\u2212", sprintf("%.3f", x))
}

legend_blocks <- summary_df %>%
  mutate(
    # 四个卡片的顶部基准纵坐标（从上到下均匀排布）
    y_top = c(5.32, 3.92, 2.52, 0.80),
    is_multiline = grepl("\n", pathway_label),
    y_stats_start = if_else(is_multiline, y_top - 0.60, y_top - 0.31),
    nes_text = paste0("NES : ", format_nes(nes)),
    p_text   = paste0("P value : ", p_label),
    n_text   = paste0("No. of genes: ", n_genes)
  )

swatch_size <- 0.25
swatch_df <- legend_blocks %>%
  transmute(
    pathway,
    color,
    xmin = 0.02,
    xmax = 0.02 + swatch_size,
    ymin = y_top + 0.01 - swatch_size,
    ymax = y_top + 0.01
  )

line_step <- 0.285
text_x <- 0.39

legend_text_df <- bind_rows(
  legend_blocks %>% transmute(x = text_x, y = y_top + 0.01, label = pathway_label),
  legend_blocks %>% transmute(x = text_x, y = y_stats_start, label = nes_text),
  legend_blocks %>% transmute(x = text_x, y = y_stats_start - line_step, label = p_text),
  legend_blocks %>% transmute(x = text_x, y = y_stats_start - 2 * line_step, label = n_text)
)

p_legend <- ggplot() +
  geom_rect(
    data = swatch_df,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = color),
    color = NA
  ) +
  geom_text(
    data = legend_text_df,
    aes(x = x, y = y, label = label),
    hjust = 0,
    vjust = 1,
    size = 4.35,
    lineheight = 0.96,
    color = "#111111",
    family = "sans"
  ) +
  scale_fill_identity() +
  coord_fixed(ratio = 1, xlim = c(0, 2.55), ylim = c(-0.42, 5.50), expand = FALSE, clip = "off") +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(t = 10, r = 8, b = 10, l = 0)
  )

# 6. 组合整图并导出 PNG 与 PDF -------------------------------------------------
final_plot <- p_main + p_legend +
  plot_layout(widths = c(1.82, 1.0)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

fig_width  <- 7.4
fig_height <- 5.4

agg_png(png_path, width = fig_width, height = fig_height, units = "in", res = 300, background = "white")
print(final_plot)
invisible(dev.off())

cairo_pdf(pdf_path, width = fig_width, height = fig_height, bg = "white")
print(final_plot)
invisible(dev.off())

cat("Rendered:", png_path, "\n")
cat("Rendered:", pdf_path, "\n")
