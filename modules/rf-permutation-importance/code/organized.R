# 模块：rf-permutation-importance
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "rf-permutation-importance")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 1. 加载绘图包并定位输入输出目录
library(ggplot2)
library(dplyr)
library(patchwork)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE))
} else {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}
root <- dirname(script_dir)
data_dir <- file.path(root, "data")

# 2. 读取置换重要性与模型拟合数据并整理排序
imp_df <- read.csv(file.path(data_dir, "rf_importance.csv"), stringsAsFactors = FALSE)
pred_df <- read.csv(file.path(data_dir, "rf_predictions.csv"), stringsAsFactors = FALSE)

stopifnot(
  nrow(imp_df) > 0L,
  all(c("predictor", "inc_mse_pct", "p_value", "sig_label") %in% names(imp_df)),
  all(c("sample_id", "split", "observed", "predicted") %in% names(pred_df))
)

imp_df <- imp_df %>%
  arrange(desc(inc_mse_pct)) %>%
  mutate(
    sig_label = ifelse(is.na(sig_label), "", sig_label),
    predictor = factor(predictor, levels = rev(predictor))
  )

pred_df <- pred_df %>%
  mutate(split = factor(split, levels = c("Train", "Test")))

# 参考图 9 色离散过渡色板（深紫 -> 灰紫 -> 暖琥珀 -> 浅黄 -> 淡绿 -> 薄荷 -> 灰青 -> 靛蓝）
ref_palette <- c(
  "#362142", "#6E567B", "#E6B067", "#F4E49C", "#EFF3B3",
  "#CBE29C", "#9ACAA6", "#6C9EAA", "#586BA4"
)
bar_colors <- setNames(
  colorRampPalette(ref_palette)(nrow(imp_df)),
  rev(levels(imp_df$predictor))
)

# 3. 基于输入表实时计算训练集与测试集 R² 与 RMSE
metrics_df <- pred_df %>%
  group_by(split) %>%
  summarise(
    n = n(),
    r2 = 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2),
    rmse = sqrt(mean((observed - predicted)^2)),
    .groups = "drop"
  )

train_m <- metrics_df[metrics_df$split == "Train", ]
test_m <- metrics_df[metrics_df$split == "Test", ]

axis_min <- floor(min(c(pred_df$observed, pred_df$predicted)) * 4) / 4 - 0.10
axis_max <- ceiling(max(c(pred_df$observed, pred_df$predicted)) * 4) / 4 + 0.10

# 4. 绘制左面板：随机森林置换重要性水平条形图
base_theme <- theme_bw(base_size = 10.5) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "#1A1A1A", linewidth = 0.72),
    axis.ticks = element_line(colour = "#1A1A1A", linewidth = 0.55),
    axis.ticks.length = unit(0.14, "cm"),
    axis.text = element_text(colour = "#111111", size = 9.8),
    axis.title = element_text(colour = "#111111", size = 10.5),
    plot.title = element_text(colour = "#111111", size = 11.2, face = "bold", hjust = 0, margin = margin(b = 6)),
    plot.subtitle = element_text(colour = "#4D4D4D", size = 8.8, hjust = 0, margin = margin(b = 6))
  )

x_max_imp <- max(imp_df$inc_mse_pct) * 1.14

p_imp <- ggplot(imp_df, aes(x = inc_mse_pct, y = predictor, fill = predictor)) +
  geom_col(width = 0.72, colour = "#444444", linewidth = 0.45) +
  geom_text(
    aes(x = inc_mse_pct + x_max_imp * 0.012, label = sig_label),
    hjust = 0, vjust = 0.62, size = 4.2, fontface = "bold", colour = "#111111"
  ) +
  scale_fill_manual(values = bar_colors, guide = "none") +
  scale_x_continuous(
    limits = c(0, x_max_imp),
    breaks = seq(0, 40, by = 10),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Permutation Importance",
    subtitle = "Soil diversity index predictors (* P < 0.05, ** P < 0.01)",
    x = "Increase in MSE (%)",
    y = NULL
  ) +
  base_theme +
  theme(
    axis.text.y = element_text(colour = "#111111", size = 9.8, margin = margin(r = 4))
  )

# 5. 绘制右面板：训练集与测试集观测-预测散点与拟合评估
split_colors <- c("Train" = "#586BA4", "Test" = "#D98A3C")
split_fills <- c("Train" = "#586BA4", "Test" = "#E6B067")

annot_text <- sprintf(
  "Train (n = %d): R\u00b2 = %.3f, RMSE = %.3f\nTest (n = %d): R\u00b2 = %.3f, RMSE = %.3f",
  train_m$n, train_m$r2, train_m$rmse,
  test_m$n, test_m$r2, test_m$rmse
)

p_fit <- ggplot(pred_df, aes(x = observed, y = predicted, colour = split, fill = split)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "#666666", linewidth = 0.65) +
  geom_point(aes(shape = split), size = 2.25, alpha = 0.80, stroke = 0.45) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.85, alpha = 0.16, show.legend = FALSE) +
  annotate(
    "label",
    x = axis_min + 0.10, y = axis_max - 0.10,
    label = annot_text,
    hjust = 0, vjust = 1,
    size = 3.05, lineheight = 1.35,
    colour = "#1A1A1A", fill = "#FAFAFA",
    linewidth = 0.30, label.r = unit(0.12, "lines"),
    label.padding = unit(0.38, "lines")
  ) +
  scale_colour_manual(values = split_colors, name = NULL) +
  scale_fill_manual(values = split_fills, name = NULL) +
  scale_shape_manual(values = c("Train" = 21, "Test" = 24), name = NULL) +
  scale_x_continuous(limits = c(axis_min, axis_max), breaks = seq(2.0, 6.0, by = 1.0), expand = c(0, 0)) +
  scale_y_continuous(limits = c(axis_min, axis_max), breaks = seq(2.0, 6.0, by = 1.0), expand = c(0, 0)) +
  coord_equal() +
  labs(
    title = "Model Fit & Generalization",
    subtitle = "Observed vs. predicted values with 1:1 reference line",
    x = "Observed Soil Diversity Index (H')",
    y = "Predicted Soil Diversity Index (H')"
  ) +
  base_theme +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.84, 0.14),
    legend.background = element_rect(fill = "#FAFAFA", colour = "#CCCCCC", linewidth = 0.35),
    legend.key = element_rect(fill = NA, colour = NA),
    legend.key.size = unit(0.45, "cm"),
    legend.text = element_text(size = 9.2, colour = "#111111"),
    legend.margin = margin(4, 7, 4, 5)
  )

# 6. 组合双面板并输出 PNG 与 PDF
figure <- (p_imp | p_fit) +
  plot_layout(widths = c(1.22, 1.0)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.margin = margin(8, 10, 8, 8))
  ) &
  theme(plot.tag = element_text(size = 12.5, face = "bold", colour = "#111111"))

ggsave(
  file.path(output_root, "preview.png"),
  plot = figure, device = ragg::agg_png,
  width = 10.6, height = 4.9, dpi = 300, bg = "white"
)
ggsave(
  file.path(output_root, "figure.pdf"),
  plot = figure, device = grDevices::cairo_pdf,
  width = 10.6, height = 4.9, bg = "white"
)
