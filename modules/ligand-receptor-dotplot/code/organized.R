# 模块：ligand-receptor-dotplot
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "ligand-receptor-dotplot")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 1. 环境加载与路径解析 -------------------------------------------------------
resolve_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

script_dir  <- resolve_script_dir()
root <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = FALSE)
data_dir    <- file.path(root, "data")

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ragg)
})

# 2. 读取合成示例数据并锁定坐标顺序 -------------------------------------------
lr_meta <- read_csv(file.path(data_dir, "lr_pairs.csv"), show_col_types = FALSE) |>
  arrange(lr_order)

dot_df <- read_csv(file.path(data_dir, "dotplot_matrix.csv"), show_col_types = FALSE)

x_levels <- dot_df |>
  distinct(col_idx, cell_pair) |>
  arrange(col_idx) |>
  pull(cell_pair)

y_levels <- lr_meta$lr_pair

dot_plot_df <- dot_df |>
  mutate(
    cell_pair = factor(cell_pair, levels = x_levels),
    lr_pair   = factor(lr_pair, levels = y_levels)
  )

# 右侧配体-受体名称标注表（重点通路暗砖红、非重点对中性灰，置于固定边框与刻度线外侧）
y_label_df <- lr_meta |>
  mutate(
    x_pos   = length(x_levels) + 0.90,
    y_pos   = lr_order,
    lab_col = ifelse(is_focal, "#8B231A", "#686868")
  )

# 3. 构建配体-受体气泡矩阵图 --------------------------------------------------
# 发散色板：深蓝 -> 浅蓝 -> 奶油黄 -> 橙 -> 深红（匹配 Scaled exp -1.5 到 2）
div_palette <- c("#3B73B9", "#8ABAE0", "#FEF2B5", "#FC9B54", "#D7261E")

p_dot <- ggplot(dot_plot_df, aes(x = cell_pair, y = lr_pair)) +
  geom_point(
    aes(size = neg_log10p, fill = scaled_exp),
    shape = 21, color = "#1A1A1A", stroke = 0.65
  ) +
  # 右侧着色配体-受体行名（位于固定面板边框与刻度线之外，精准齐平）
  geom_text(
    data = y_label_df,
    aes(x = x_pos, y = y_pos, label = lr_pair, color = lab_col),
    hjust = 0, vjust = 0.5, size = 3.9, family = "sans",
    inherit.aes = FALSE, show.legend = FALSE
  ) +
  scale_color_identity() +
  scale_y_discrete(position = "right") +
  scale_x_discrete() +
  scale_fill_gradientn(
    colours = div_palette,
    limits  = c(-1.5, 2.0),
    breaks  = c(-1, 0, 1, 2),
    oob     = scales::squish,
    name    = "Scaled exp"
  ) +
  scale_size_continuous(
    limits = c(0, 5),
    breaks = 0:5,
    range  = c(1.3, 8.8),
    name   = "-log10(pvalue + 1e-05)"
  ) +
  guides(
    size = guide_legend(
      order = 1,
      override.aes = list(fill = "white", color = "#1A1A1A", stroke = 0.65),
      theme = theme(
        legend.title.position = "left",
        legend.title = element_text(angle = 90, hjust = 0.5, vjust = 0.5, size = 9.8, color = "#111111"),
        legend.text  = element_text(size = 9.0, color = "#111111"),
        legend.key.height = unit(12, "pt"),
        legend.key.width  = unit(18, "pt"),
        legend.key.spacing.y = unit(1.5, "pt")
      )
    ),
    fill = guide_colorbar(
      order = 2,
      barwidth  = unit(11, "pt"),
      barheight = unit(80, "pt"),
      ticks = FALSE,
      frame.colour = NA,
      theme = theme(
        legend.title.position = "left",
        legend.title = element_text(angle = 90, hjust = 0.5, vjust = 0.5, size = 9.8, color = "#111111"),
        legend.text  = element_text(size = 9.0, color = "#111111")
      )
    )
  ) +
  # 面板左上角粗体标签 G（精确位于黑框外左上角，避免压线）
  annotate(
    "text",
    x = -0.15, y = length(y_levels) + 0.92,
    label = "G", fontface = "bold", size = 6.8,
    hjust = 0.5, vjust = 0.5, color = "#111111", family = "sans"
  ) +
  # 锁定主面板左右边界为 [0.38, 12.62]，保证左右对称且右侧标签不撑宽边框
  coord_cartesian(
    xlim   = c(0.38, length(x_levels) + 0.62),
    ylim   = c(0.38, length(y_levels) + 0.62),
    expand = FALSE,
    clip   = "off"
  ) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 11, base_family = "sans") +
  theme(
    panel.background   = element_rect(fill = "white", color = NA),
    panel.border       = element_rect(color = "#1A1A1A", fill = NA, linewidth = 0.75),
    panel.grid.major   = element_line(color = "#E6E6E6", linewidth = 0.42),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(angle = 62, hjust = 1, vjust = 1, size = 10.0, color = "#111111"),
    axis.text.y.right  = element_blank(),
    axis.ticks.x       = element_line(color = "#1A1A1A", linewidth = 0.55),
    axis.ticks.y.right = element_line(color = "#1A1A1A", linewidth = 0.55),
    axis.ticks.length  = unit(4, "pt"),
    # 将双图例安放在右下角空白区，留足底部空间避免裁切
    legend.position        = "inside",
    legend.position.inside = c(1.04, -0.02),
    legend.justification   = c(0, 1),
    legend.box             = "horizontal",
    legend.box.just        = "center",
    legend.spacing.x       = unit(10, "pt"),
    legend.margin          = margin(0, 0, 0, 0),
    legend.background      = element_rect(fill = NA, color = NA),
    legend.key             = element_rect(fill = NA, color = NA),
    plot.background        = element_rect(fill = "white", color = NA),
    plot.margin            = margin(t = 28, r = 195, b = 36, l = 38)
  )

# 4. 导出高分辨率 PNG 与矢量 PDF ----------------------------------------------
fig_width  <- 7.8
fig_height <- 7.5

ragg::agg_png(
  filename = file.path(output_root, "preview.png"),
  width = fig_width, height = fig_height, units = "in", res = 300,
  background = "white"
)
print(p_dot)
invisible(dev.off())

grDevices::cairo_pdf(
  filename = file.path(output_root, "figure.pdf"),
  width = fig_width, height = fig_height, bg = "white"
)
print(p_dot)
invisible(dev.off())

message("Rendered 07-ligand-receptor-dotplot successfully.")
