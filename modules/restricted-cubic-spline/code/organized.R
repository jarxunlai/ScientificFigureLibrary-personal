# 模块：restricted-cubic-spline
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "restricted-cubic-spline")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 用途：绘制四节点限制性立方样条的调整后 HR 曲线。
# 输入：data/spline-curve.csv、data/spline-knots.csv。输出：preview.png、figure.pdf。

# ---- 0. 环境与路径 -----------------------------------------------------------
library(ggplot2)

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
stopifnot(length(script_file) == 1L)
root <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
data_dir <- file.path(root, "data")

# ---- 1. 读取估计曲线与节点 ---------------------------------------------------
curve <- read.csv(file.path(data_dir, "spline-curve.csv"))
knots <- read.csv(file.path(data_dir, "spline-knots.csv"))
reference_score <- unique(curve$reference_score)
reference_row <- match(reference_score, curve$exposure_score)
stopifnot(
  all(is.finite(as.matrix(curve))), !is.unsorted(curve$exposure_score, strictly = TRUE),
  length(reference_score) == 1L, !is.na(reference_row),
  all(curve$lower > 0 & curve$lower <= curve$hr & curve$hr <= curve$upper),
  all(abs(as.numeric(curve[reference_row, c("hr", "lower", "upper")]) - 1) < 1e-8),
  nrow(knots) == 4L, all(is.finite(as.matrix(knots))),
  !is.unsorted(knots$exposure_score, strictly = TRUE),
  all(knots$exposure_score >= min(curve$exposure_score) & knots$exposure_score <= max(curve$exposure_score))
)
knots_label <- paste(formatC(knots$exposure_score, format = "f", digits = 1L), collapse = ", ")

# ---- 2. 绘制调整后 HR、置信带和参照线 ----------------------------------------
# 线性 HR 轴沿用教程。垂直参照线标记比较基准，水平线标记 HR = 1。
plot <- ggplot(curve, aes(exposure_score, hr)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey82", colour = NA) +
  geom_hline(yintercept = 1, colour = "steelblue", linetype = "dashed", linewidth = 0.78) +
  geom_vline(xintercept = reference_score, colour = "red3", linetype = "dashed", linewidth = 0.70) +
  geom_line(colour = "grey12", linewidth = 0.90) +
  scale_x_continuous(n.breaks = 6L, expand = expansion(mult = 0.025)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.055))) +
  labs(
    x = "Exposure score (a.u.)",
    y = "Adjusted hazard ratio",
    caption = sprintf("Pointwise 95%% CI shaded  |  Reference: %s  |  Knots: %s", reference_score, knots_label)
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(colour = "grey20"),
    plot.caption = element_text(size = 9, colour = "grey30", hjust = 0, margin = margin(t = 12)),
    plot.margin = margin(12, 14, 9, 10)
  )

# ---- 3. 从同一图对象输出 PNG 和 PDF -----------------------------------------
width_in <- 6.4
height_in <- 4.55
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

ggsave(file.path(output_root, "preview.png"), plot = plot, device = ragg::agg_png,
  width = width_in, height = height_in, dpi = 300, bg = "white"
)
ggsave(file.path(output_root, "figure.pdf"), plot = plot, device = pdf_device,
  width = width_in, height = height_in, bg = "white"
)
