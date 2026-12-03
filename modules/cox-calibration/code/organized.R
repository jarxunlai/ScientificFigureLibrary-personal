# 模块：cox-calibration
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "cox-calibration")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 用途：绘制训练队列和独立模拟验证队列的固定时间点 Cox 校准图。
# 输入：data/calibration.csv。输出：preview.png、figure.pdf。

# ---- 0. 环境与路径 -----------------------------------------------------------
library(ggplot2)

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
stopifnot(length(script_file) == 1L)
root <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))

# ---- 1. 读取并核对分组结果 ---------------------------------------------------
calibration <- read.csv(file.path(root, "data", "calibration.csv"))
cohorts <- c("Training", "Validation")
probability_columns <- c("predicted", "observed", "lower", "upper")
probabilities <- as.matrix(calibration[probability_columns])
horizon_days <- unique(calibration$horizon_days)
stopifnot(
  nrow(calibration) > 0L,
  setequal(calibration$cohort, cohorts),
  length(horizon_days) == 1L, is.finite(horizon_days), horizon_days > 0,
  !anyDuplicated(calibration[c("cohort", "group")]),
  all(is.finite(probabilities)), all(probabilities >= 0 & probabilities <= 1),
  all(calibration$lower <= calibration$observed & calibration$observed <= calibration$upper)
)
calibration$cohort <- factor(calibration$cohort, levels = cohorts)

# 两面板及横纵轴共用范围，涵盖实际区间；理想线在该范围内保持 45 度。
axis_min <- max(0, floor(10 * min(probabilities)) / 10)
axis_limits <- c(axis_min, 1)
axis_breaks <- seq(axis_min, 1, by = 0.1)
ideal <- data.frame(start = axis_min, end = 1)
legend_colors <- c(
  "Ideal (1:1)" = "grey63",
  "Observed KM" = "tomato",
  "Pointwise 95% CI" = "#2166AC"
)
cohort_labels <- c(Training = "Training (apparent)", Validation = "Validation (held out)")

# ---- 2. 绘制固定时间点校准曲线 -----------------------------------------------
plot <- ggplot(calibration, aes(predicted, observed)) +
  geom_segment(
    data = ideal, aes(x = start, y = start, xend = end, yend = end, colour = "Ideal (1:1)"),
    inherit.aes = FALSE, linetype = "dotted", linewidth = 0.78
  ) +
  geom_errorbar(aes(ymin = lower, ymax = upper, colour = "Pointwise 95% CI"),
    width = 0.011, linewidth = 0.55
  ) +
  geom_line(aes(colour = "Observed KM"), linewidth = 0.83) +
  geom_point(aes(colour = "Observed KM"), size = 2.6) +
  facet_wrap(vars(cohort), nrow = 1L, labeller = as_labeller(cohort_labels)) +
  scale_colour_manual(values = legend_colors, breaks = names(legend_colors)) +
  scale_x_continuous(breaks = axis_breaks, labels = function(x) sprintf("%.1f", x)) +
  scale_y_continuous(breaks = axis_breaks, labels = function(x) sprintf("%.1f", x)) +
  coord_fixed(xlim = axis_limits, ylim = axis_limits, expand = FALSE) +
  labs(
    x = sprintf("Predicted %d-day survival", horizon_days),
    y = sprintf("Observed %d-day survival", horizon_days),
    colour = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "grey20", linewidth = 0.65),
    panel.spacing = grid::unit(24, "pt"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text = element_text(colour = "grey20"),
    legend.position = "bottom",
    legend.key.width = grid::unit(18, "pt"),
    plot.margin = margin(10, 14, 8, 10)
  )

# ---- 3. 从同一图对象输出 PNG 和 PDF -----------------------------------------
width_in <- 8.8
height_in <- 4.6
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

ggsave(file.path(output_root, "preview.png"), plot = plot, device = ragg::agg_png,
  width = width_in, height = height_in, dpi = 300, bg = "white"
)
ggsave(file.path(output_root, "figure.pdf"), plot = plot, device = pdf_device,
  width = width_in, height = height_in, bg = "white"
)
