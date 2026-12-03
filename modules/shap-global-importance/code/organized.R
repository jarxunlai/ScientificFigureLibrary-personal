# 模块：shap-global-importance
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "shap-global-importance")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 1. 加载绘图包并定位输入输出目录
library(ggplot2)
library(dplyr)
library(ggbeeswarm)
library(viridisLite)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE))
} else {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}
root <- dirname(script_dir)
data_dir <- file.path(root, "data")

# 2. 读取 SHAP 归因表，按 mean(|SHAP|) 降序排列并对特征值做 [0, 1] 归一化
shap_df <- read.csv(file.path(data_dir, "shap_values.csv"), stringsAsFactors = FALSE)

stopifnot(
  nrow(shap_df) > 0L,
  all(c("sample_id", "feature", "feature_value", "shap_value") %in% names(shap_df))
)

summary_df <- shap_df %>%
  group_by(feature) %>%
  summarise(mean_abs_shap = mean(abs(shap_value)), .groups = "drop") %>%
  arrange(desc(mean_abs_shap))

feature_order <- rev(summary_df$feature)
summary_df <- summary_df %>%
  mutate(
    feature = factor(feature, levels = feature_order),
    label_txt = sprintf("%.3f", mean_abs_shap)
  )

shap_df <- shap_df %>%
  group_by(feature) %>%
  mutate(
    val_min = min(feature_value),
    val_max = max(feature_value),
    scaled_value = ifelse(val_max > val_min, (feature_value - val_min) / (val_max - val_min), 0.5)
  ) %>%
  ungroup() %>%
  mutate(feature = factor(feature, levels = feature_order))

# 3. 计算左侧数值列位置与横轴范围，确保数值标签与蜂群散点清晰不重叠
min_shap <- min(shap_df$shap_value)
max_shap <- max(shap_df$shap_value)
span_shap <- max_shap - min_shap

num_x <- min_shap - span_shap * 0.14
x_left <- min_shap - span_shap * 0.25
x_right <- max_shap + span_shap * 0.06

# 4. 绘制融合浅色均值背景条、数值标注与蜂群散点的全局 SHAP 重要性图
figure <- ggplot(shap_df, aes(x = shap_value, y = feature)) +
  # 浅色均值绝对 SHAP 背景条（高度略宽于蜂群散点，与 shapviz kind = "both" 风格一致）
  geom_col(
    data = summary_df,
    aes(x = mean_abs_shap, y = feature),
    width = 0.70, fill = "#F5A623", alpha = 0.24,
    colour = NA, inherit.aes = FALSE
  ) +
  # 零基准竖线
  geom_vline(xintercept = 0, colour = "#8C8C8C", linewidth = 0.55) +
  # 左侧对齐的 mean(|SHAP|) 数值列（复刻 shapviz show_numbers 布局）
  geom_text(
    data = summary_df,
    aes(x = num_x, y = feature, label = label_txt),
    hjust = 0.5, vjust = 0.5, size = 3.45, colour = "#1A1A1A",
    inherit.aes = FALSE
  ) +
  annotate(
    "text",
    x = num_x, y = length(feature_order) + 0.54,
    label = "mean(|SHAP|)",
    hjust = 0.5, vjust = 0, size = 3.05, fontface = "bold", colour = "#4A4A4A"
  ) +
  # 水平方向 quasirandom 蜂群散点
  ggbeeswarm::geom_quasirandom(
    aes(colour = scaled_value),
    orientation = "y",
    width = 0.34,
    bandwidth = 0.55,
    size = 1.75,
    alpha = 0.92
  ) +
  # shapviz 默认 inferno 截断渐变（紫 -> 玫红 -> 橙 -> 金黄）
  scale_colour_viridis_c(
    option = "inferno",
    begin = 0.22,
    end = 0.88,
    limits = c(0, 1),
    breaks = c(0, 1),
    labels = c("Low", "High"),
    name = "Feature value",
    guide = guide_colorbar(
      barwidth = unit(0.32, "cm"),
      barheight = unit(6.2, "cm"),
      ticks = FALSE,
      title.position = "left",
      title.hjust = 0.5,
      title.theme = element_text(angle = 90, size = 10.8, colour = "#111111", margin = margin(r = 6)),
      label.theme = element_text(size = 9.8, colour = "#111111")
    )
  ) +
  scale_x_continuous(
    limits = c(x_left, x_right),
    breaks = seq(-1, 2, by = 0.5),
    expand = c(0, 0)
  ) +
  scale_y_discrete(expand = expansion(add = c(0.60, 0.98))) +
  labs(x = "SHAP value", y = NULL) +
  theme_gray(base_size = 11) +
  theme(
    panel.background = element_rect(fill = "#EFEFEF", colour = NA),
    panel.grid.major = element_line(colour = "#FFFFFF", linewidth = 0.65),
    panel.grid.minor = element_blank(),
    axis.ticks = element_line(colour = "#333333", linewidth = 0.45),
    axis.text.y = element_text(colour = "#2B2B2B", size = 10.2, margin = margin(r = 4)),
    axis.text.x = element_text(colour = "#2B2B2B", size = 9.8, margin = margin(t = 3)),
    axis.title.x = element_text(colour = "#111111", size = 11.4, margin = margin(t = 7)),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.box.margin = margin(l = 4),
    plot.background = element_rect(fill = "#FFFFFF", colour = NA),
    plot.margin = margin(10, 12, 10, 8)
  )

# 5. 输出高分辨率 PNG 与矢量 PDF
ggsave(
  file.path(output_root, "preview.png"),
  plot = figure, device = ragg::agg_png,
  width = 8.8, height = 5.6, dpi = 300, bg = "white"
)
ggsave(
  file.path(output_root, "figure.pdf"),
  plot = figure, device = grDevices::cairo_pdf,
  width = 8.8, height = 5.6, bg = "white"
)
