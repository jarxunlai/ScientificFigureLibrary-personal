# 模块：marker-lollipop-go
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "marker-lollipop-go")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 1. 环境设置与路径定位 -------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0L) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE))
} else {
  file.path(getwd(), "code")
}
root <- dirname(script_dir)

# 2. 读取数据并锁定双面板共用行序与配色 ---------------------------------------
marker_go <- read.csv(file.path(root, "data", "marker_go.csv"), stringsAsFactors = FALSE)
stopifnot(
  nrow(marker_go) > 0L,
  !anyDuplicated(marker_go$row_order),
  !anyDuplicated(marker_go$cell_type),
  all(is.finite(marker_go$marker_count) & marker_go$marker_count >= 0),
  all(is.finite(marker_go$p_value) & marker_go$p_value > 0 & marker_go$p_value <= 1)
)

marker_go <- marker_go[order(marker_go$row_order), ]
marker_go$cell_type <- factor(marker_go$cell_type, levels = rev(marker_go$cell_type))
marker_go$log_p <- -log10(marker_go$p_value)

palette_order <- c(
  "#D85656", "#5FAB5E", "#DEB271", "#E1A99A", "#CEE5A0", "#72C3E3",
  "#D43B63", "#D796C3", "#9B3683", "#294B2E", "#B49269", "#E69F2F",
  "#66A4B8", "#5BC5BA", "#EB2B1E", "#805097", "#020202"
)
stopifnot(nrow(marker_go) <= length(palette_order))
cell_palette <- setNames(palette_order[seq_len(nrow(marker_go))], as.character(marker_go$cell_type))

marker_limit <- max(1700, max(marker_go$marker_count) * 1.08)
score_limit <- max(38, max(marker_go$log_p) * 1.05)
row_scale <- scale_y_discrete(expand = expansion(add = 0.65), drop = FALSE)

# 3. 构建左侧标记基因棒棒糖图与右侧 GO 富集条形图 -----------------------------
base_panel_theme <- theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.95),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13.5, colour = "black", margin = margin(b = 8)),
    axis.text.x = element_text(colour = "black", size = 11.5, margin = margin(t = 4)),
    axis.ticks.x = element_line(colour = "black", linewidth = 0.72),
    axis.ticks.length = unit(0.14, "cm"),
    legend.position = "none"
  )

p_left <- ggplot(marker_go, aes(y = cell_type)) +
  geom_segment(
    aes(x = 0, xend = marker_count, yend = cell_type),
    colour = "#D0D0D0",
    linewidth = 0.80
  ) +
  geom_point(aes(x = marker_count, colour = cell_type), size = 5.0) +
  scale_colour_manual(values = cell_palette) +
  scale_x_continuous(
    limits = c(0, marker_limit),
    breaks = c(0, 800, 1600),
    expand = expansion(mult = c(0, 0))
  ) +
  row_scale +
  labs(title = "Cell marker numbers", x = NULL, y = NULL, tag = "c") +
  base_panel_theme +
  theme(
    axis.text.y = element_text(hjust = 1, colour = "black", size = 11.5, margin = margin(r = 4)),
    axis.ticks.y = element_line(colour = "black", linewidth = 0.72),
    plot.tag = element_text(size = 17, face = "bold", colour = "black"),
    plot.tag.position = c(0.02, 0.99),
    plot.margin = margin(t = 10, r = 8, b = 8, l = 6)
  )

p_right <- ggplot(marker_go, aes(y = cell_type)) +
  geom_col(aes(x = log_p, fill = cell_type), width = 0.64, alpha = 0.55) +
  geom_text(
    aes(x = 0.35, label = go_term),
    hjust = 0,
    vjust = 0.5,
    size = 3.85,
    colour = "#080808"
  ) +
  scale_fill_manual(values = cell_palette) +
  scale_x_continuous(
    limits = c(0, score_limit),
    breaks = seq(0, 30, by = 10),
    expand = expansion(mult = c(0.032, 0.03))
  ) +
  row_scale +
  labs(title = "GO enrichment item", x = "-log10(Pvalue)", y = NULL) +
  base_panel_theme +
  theme(
    axis.title.x = element_text(face = "bold", size = 13, colour = "black", margin = margin(t = 6)),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(t = 10, r = 10, b = 8, l = 4)
  )

# 4. 组合双面板并导出高分辨率 PNG 与矢量 PDF ----------------------------------
figure <- wrap_plots(p_left, p_right, nrow = 1, widths = c(1, 1.32))

ggsave(
  filename = file.path(output_root, "preview.png"),
  plot = figure,
  device = ragg::agg_png,
  width = 9.0,
  height = 5.8,
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(output_root, "figure.pdf"),
  plot = figure,
  device = grDevices::cairo_pdf,
  width = 9.0,
  height = 5.8,
  bg = "white"
)
