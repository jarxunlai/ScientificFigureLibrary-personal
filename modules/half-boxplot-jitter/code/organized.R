# =============================================================================
# 分半箱线抖动散点图（纯 ggplot2 原生实现，兼容 ggplot2 4.x，无需 gghalves）
# 左侧：真实分半箱线（上下须线 + Q1-Q3 半箱矩形 + 中位横线 + 离群点）
# 右侧：半侧分组着色抖动散点（Specialist phage vs Generalist phage）
# =============================================================================

script_dir <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")),
  error = function(e) {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/")) else normalizePath(getwd(), winslash = "/")
  }
)
root <- if (basename(script_dir) == "code") dirname(script_dir) else script_dir
out_dir <- file.path(root, "output", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

# ---- 1. 构造可复现的 20 组 OTU 相关性分布示例数据 ----------------------------
set.seed(20260911)
otu_levels <- paste0("otu", 1:20)
min_vals <- runif(20, min = -0.30, max = 0.08)
max_vals <- runif(20, min = 0.25, max = 0.90)

data <- bind_rows(lapply(seq_along(otu_levels), function(i) {
  # 用微偏态混合分布模拟真实相关系数的箱线与离群结构
  vals <- pmin(0.96, pmax(-0.45, runif(100, min = min_vals[i], max = max_vals[i]) + rnorm(100, 0, 0.04)))
  data.frame(
    otus = otu_levels[i],
    x_id = i,
    correlation = vals,
    group = sample(c("Specialist phage", "Generalist phage"), 100, replace = TRUE),
    stringsAsFactors = FALSE
  )
}))
data$otus <- factor(data$otus, levels = otu_levels)

# ---- 2. 计算每组箱线五数概括与离群点（纯 ggplot2 几何层，零第三方扩展依赖） ----
box_stats <- data %>%
  group_by(otus, x_id) %>%
  summarise(
    q25 = unname(quantile(correlation, 0.25)),
    q50 = unname(quantile(correlation, 0.50)),
    q75 = unname(quantile(correlation, 0.75)),
    iqr = q75 - q25,
    ymin = min(correlation[correlation >= (q25 - 1.5 * iqr)]),
    ymax = max(correlation[correlation <= (q75 + 1.5 * iqr)]),
    .groups = "drop"
  )

outliers_df <- data %>%
  inner_join(box_stats %>% select(otus, q25, q75, iqr), by = "otus") %>%
  filter(correlation < (q25 - 1.5 * iqr) | correlation > (q75 + 1.5 * iqr))

# 左半箱占 [x_id - 0.36, x_id - 0.04]，右半抖动散点占 [x_id + 0.05, x_id + 0.35]
box_left  <- -0.36
box_right <- -0.04
box_mid   <- (box_left + box_right) / 2
data$x_jitter <- data$x_id + runif(nrow(data), min = 0.05, max = 0.35)

# ---- 3. 绘图 ----------------------------------------------------------------
p <- ggplot() +
  geom_hline(yintercept = 0, color = "grey65", linetype = "dashed", linewidth = 0.45) +
  # 左半侧上下须线与端帽
  geom_segment(
    data = box_stats,
    aes(x = x_id + box_mid, xend = x_id + box_mid, y = ymin, yend = q25),
    color = "grey25", linewidth = 0.42
  ) +
  geom_segment(
    data = box_stats,
    aes(x = x_id + box_mid, xend = x_id + box_mid, y = q75, yend = ymax),
    color = "grey25", linewidth = 0.42
  ) +
  geom_segment(
    data = box_stats,
    aes(x = x_id + box_left * 0.75 + box_right * 0.25, xend = x_id + box_left * 0.25 + box_right * 0.75, y = ymin, yend = ymin),
    color = "grey25", linewidth = 0.40
  ) +
  geom_segment(
    data = box_stats,
    aes(x = x_id + box_left * 0.75 + box_right * 0.25, xend = x_id + box_left * 0.25 + box_right * 0.75, y = ymax, yend = ymax),
    color = "grey25", linewidth = 0.40
  ) +
  # 左半侧 Q1-Q3 矩形箱体与中位线
  geom_rect(
    data = box_stats,
    aes(xmin = x_id + box_left, xmax = x_id + box_right, ymin = q25, ymax = q75),
    fill = "#75aadb", color = "grey20", alpha = 0.72, linewidth = 0.42
  ) +
  geom_segment(
    data = box_stats,
    aes(x = x_id + box_left, xend = x_id + box_right, y = q50, yend = q50),
    color = "grey15", linewidth = 0.78
  ) +
  # 左半侧离群点（若有）
  geom_point(
    data = outliers_df,
    aes(x = x_id + box_mid, y = correlation),
    color = "grey25", size = 0.9, shape = 16
  ) +
  # 右半侧分组抖动散点
  geom_point(
    data = data,
    aes(x = x_jitter, y = correlation, color = group),
    size = 0.85, alpha = 0.88
  ) +
  scale_x_continuous(
    breaks = seq_along(otu_levels),
    labels = otu_levels,
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_color_manual(
    name = NULL,
    values = c("Generalist phage" = "#a1b4c3", "Specialist phage" = "#f3b562")
  ) +
  labs(x = "otus", y = "correlation") +
  guides(color = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(color = "black", size = 9.5),
    axis.text.y = element_text(color = "black", size = 9.5),
    axis.title = element_text(color = "black", size = 11)
  )

ggsave(file.path(out_dir, "plot.pdf"), p, width = 10.5, height = 4.8, bg = "white")
ggsave(file.path(out_dir, "plot.png"), p, width = 10.5, height = 4.8, dpi = 240, bg = "white")
ggsave(file.path(root, "preview.png"), p, width = 10.5, height = 4.8, dpi = 240, bg = "white")
message("wrote half-boxplot-jitter preview.png")
