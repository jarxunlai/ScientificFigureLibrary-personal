# =============================================================================
# 配对箱线散点连线图（分面贝塞尔曲线配对 & 双时间点虚线配对双样式）
# 纯 ggplot2 + ggforce 原生实现，内建配对 Wilcoxon 显著性标注，兼容 ggplot2 4.x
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
  library(tidyr)
  library(ggforce)
})

# ---- 样式一（主预览）：多分面配对箱线 + 平滑三次贝塞尔个体连线 + 配对检验 P 值 ----
set.seed(20260912)
classes <- c("Cohort A", "Cohort B", "Cohort C")
paired_df <- bind_rows(lapply(seq_along(classes), function(k) {
  n_sub <- 14
  base_val <- rnorm(n_sub, mean = 0.2 * k, sd = 0.75)
  shift <- c(0.85, 0.18, -0.72)[k]
  after_val <- base_val + shift + rnorm(n_sub, 0, 0.38)
  bind_rows(
    data.frame(subject = paste0(classes[k], "_", seq_len(n_sub)), class = classes[k], treatment = "Baseline", x_num = 1, value = base_val),
    data.frame(subject = paste0(classes[k], "_", seq_len(n_sub)), class = classes[k], treatment = "Treated",  x_num = 2, value = after_val)
  )
}))
paired_df$treatment <- factor(paired_df$treatment, levels = c("Baseline", "Treated"))
paired_df$class <- factor(paired_df$class, levels = classes)

# 构造每名受试者从 x=1 到 x=2 的四控制点三次贝塞尔曲线
wide_df <- paired_df %>%
  select(subject, class, treatment, value) %>%
  pivot_wider(names_from = treatment, values_from = value)

bezier_df <- bind_rows(
  wide_df %>% transmute(subject, class, pt_order = 1L, x = 1.00, y = Baseline),
  wide_df %>% transmute(subject, class, pt_order = 2L, x = 1.32, y = Baseline),
  wide_df %>% transmute(subject, class, pt_order = 3L, x = 1.68, y = Treated),
  wide_df %>% transmute(subject, class, pt_order = 4L, x = 2.00, y = Treated)
) %>%
  arrange(class, subject, pt_order)

pval_df <- wide_df %>%
  group_by(class) %>%
  summarise(
    p = wilcox.test(Treated, Baseline, paired = TRUE, exact = FALSE)$p.value,
    y_pos = max(c(Baseline, Treated)) + 0.35,
    label = ifelse(p < 0.001, sprintf("Paired Wilcoxon p = %.2e", p), sprintf("Paired Wilcoxon p = %.3f", p)),
    .groups = "drop"
  )

pal_pair <- c("Baseline" = "#8da0cb", "Treated" = "#fc8d62")

p_faceted <- ggplot(paired_df, aes(x = x_num, y = value)) +
  stat_boxplot(
    aes(group = treatment, color = treatment),
    geom = "errorbar", width = 0.16, linewidth = 0.45
  ) +
  geom_boxplot(
    aes(group = treatment, fill = treatment),
    width = 0.36, alpha = 0.78, color = "grey20", outlier.shape = NA, linewidth = 0.45
  ) +
  ggforce::geom_bezier(
    data = bezier_df,
    aes(x = x, y = y, group = subject),
    color = "grey35", alpha = 0.55, linewidth = 0.35
  ) +
  geom_point(
    aes(fill = treatment),
    shape = 21, color = "grey15", size = 2.1, stroke = 0.35
  ) +
  geom_text(
    data = pval_df,
    aes(x = 1.5, y = y_pos, label = label),
    inherit.aes = FALSE, size = 3.3, color = "grey15"
  ) +
  facet_wrap(~ class, nrow = 1) +
  scale_x_continuous(breaks = c(1, 2), labels = c("Baseline", "Treated"), limits = c(0.55, 2.45)) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.12))) +
  scale_fill_manual(values = pal_pair) +
  scale_color_manual(values = pal_pair) +
  labs(x = NULL, y = "Normalized score") +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "#f2f3ee", color = "grey30", linewidth = 0.5),
    strip.text = element_text(size = 11, face = "bold", color = "black"),
    panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.5),
    axis.text = element_text(color = "black", size = 10)
  )

ggsave(file.path(out_dir, "paired_boxplot_bezier.pdf"), p_faceted, width = 8.6, height = 4.4, bg = "white")
ggsave(file.path(out_dir, "paired_boxplot_bezier.png"), p_faceted, width = 8.6, height = 4.4, dpi = 240, bg = "white")
ggsave(file.path(root, "preview.png"), p_faceted, width = 8.6, height = 4.4, dpi = 240, bg = "white")
message("wrote paired_boxplot_bezier preview.png")
