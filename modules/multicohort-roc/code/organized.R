# 模块：multicohort-roc
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "multicohort-roc")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 1. 环境设置与路径定位 -------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(pROC)
  library(patchwork)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0L) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE))
} else {
  file.path(getwd(), "code")
}
root <- dirname(script_dir)
data_file <- file.path(root, "data", "scores.csv")

# 2. 读取评分数据并计算各组 ROC 曲线与指标 ------------------------------------
scores <- read.csv(data_file, stringsAsFactors = FALSE)
stopifnot(
  nrow(scores) > 0L,
  all(c("outcome", "score", "baseline_negative", "split", "region") %in% names(scores)),
  all(scores$outcome %in% c(0L, 1L)),
  all(is.finite(scores$score))
)

compute_roc_group <- function(df, group_col, group_levels) {
  curve_list <- vector("list", length(group_levels))
  stat_list <- vector("list", length(group_levels))

  for (idx in seq_along(group_levels)) {
    grp <- group_levels[idx]
    sub_df <- df[df[[group_col]] == grp, , drop = FALSE]
    roc_obj <- pROC::roc(
      response = sub_df$outcome,
      predictor = sub_df$score,
      levels = c(0, 1),
      direction = "<",
      quiet = TRUE
    )
    auc_val <- as.numeric(pROC::auc(roc_obj))
    best_acc <- pROC::coords(
      roc_obj,
      x = "best",
      ret = "accuracy",
      best.method = "youden",
      transpose = FALSE
    )$accuracy[1]

    # 按特异度降序、灵敏度升序排列以形成清晰阶梯曲线
    pts <- data.frame(
      specificity = roc_obj$specificities,
      sensitivity = roc_obj$sensitivities,
      stringsAsFactors = FALSE
    )
    pts <- pts[order(-pts$specificity, pts$sensitivity), ]
    pts$group <- grp
    curve_list[[idx]] <- pts

    stat_list[[idx]] <- data.frame(
      group = grp,
      auc_label = sprintf("%s AUC = %.3f", grp, auc_val),
      acc_label = sprintf("Accuracy: %.3f", best_acc),
      stringsAsFactors = FALSE
    )
  }

  curves <- do.call(rbind, curve_list)
  curves$group <- factor(curves$group, levels = group_levels)
  stats <- do.call(rbind, stat_list)
  stats$group <- factor(stats$group, levels = group_levels)
  list(curves = curves, stats = stats)
}

# Panel E：Baseline Negative 子集按 Train / Test / Validation 分组
panel_e_levels <- c("Train", "Test", "Validation")
panel_e_colors <- c(Train = "#1F7A7A", Test = "#B5188C", Validation = "#F58216")
res_e <- compute_roc_group(
  scores[scores$baseline_negative == 1L, , drop = FALSE],
  group_col = "split",
  group_levels = panel_e_levels
)
res_e$stats$y_auc <- c(0.55, 0.34, 0.13)
res_e$stats$y_acc <- c(0.46, 0.25, 0.04)

# Panel F：全部样本按 Region A / Region B / Region C 分组
panel_f_levels <- c("Region A", "Region B", "Region C")
panel_f_colors <- c("Region A" = "#E62E35", "Region B" = "#43AA42", "Region C" = "#00AEED")
res_f <- compute_roc_group(
  scores,
  group_col = "region",
  group_levels = panel_f_levels
)
res_f$stats$y_auc <- c(0.55, 0.34, 0.13)
res_f$stats$y_acc <- c(0.46, 0.25, 0.04)

# 3. 构建双面板 ROC 对比图 ----------------------------------------------------
build_roc_panel <- function(res, palette, panel_title, show_y = TRUE) {
  p <- ggplot(res$curves, aes(x = specificity, y = sensitivity, colour = group)) +
    geom_path(linewidth = 1.05, alpha = 0.92, lineend = "butt", linejoin = "mitre") +
    geom_text(
      data = res$stats,
      aes(x = 0.015, y = y_auc, label = auc_label, colour = group),
      inherit.aes = FALSE,
      hjust = 1,
      vjust = 0.5,
      size = 5.1,
      fontface = "bold"
    ) +
    geom_text(
      data = res$stats,
      aes(x = 0.015, y = y_acc, label = acc_label, colour = group),
      inherit.aes = FALSE,
      hjust = 1,
      vjust = 0.5,
      size = 4.0,
      fontface = "plain"
    ) +
    scale_colour_manual(values = palette) +
    scale_x_reverse(
      limits = c(1, 0),
      breaks = seq(1, 0, by = -0.25),
      minor_breaks = seq(0.875, 0.125, by = -0.25),
      labels = sprintf("%.2f", seq(1, 0, by = -0.25)),
      expand = expansion(mult = c(0.045, 0.045))
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25),
      minor_breaks = seq(0.125, 0.875, by = 0.25),
      labels = sprintf("%.2f", seq(0, 1, by = 0.25)),
      expand = expansion(mult = c(0.045, 0.045))
    ) +
    coord_fixed(ratio = 1) +
    labs(
      title = panel_title,
      x = "Specificity",
      y = if (show_y) "Sensitivity" else NULL
    ) +
    theme_bw(base_size = 13) +
    theme(
      panel.background = element_rect(fill = "white", colour = NA),
      panel.grid.major = element_line(colour = "#E3E3E3", linewidth = 0.45),
      panel.grid.minor = element_line(colour = "#F0F0F0", linewidth = 0.35),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.65),
      plot.title = element_text(hjust = 0.5, size = 15, face = "plain", colour = "black", margin = margin(b = 7)),
      axis.title.x = element_text(size = 15, colour = "black", margin = margin(t = 5)),
      axis.title.y = element_text(size = 15, colour = "black", margin = margin(r = 6)),
      axis.text.x = element_text(size = 13, colour = "black", margin = margin(t = 4)),
      axis.text.y = if (show_y) element_text(size = 13, colour = "black", margin = margin(r = 4)) else element_blank(),
      axis.ticks.x = element_line(colour = "black", linewidth = 0.65),
      axis.ticks.y = if (show_y) element_line(colour = "black", linewidth = 0.65) else element_blank(),
      axis.ticks.length = unit(0.14, "cm"),
      legend.position = "none",
      plot.margin = margin(t = 8, r = 10, b = 6, l = if (show_y) 6 else 10)
    )
  p
}

p_e <- build_roc_panel(res_e, panel_e_colors, "Cohort A (Baseline Negative)", show_y = TRUE) +
  labs(tag = "E")
p_f <- build_roc_panel(res_f, panel_f_colors, "Validation by Region", show_y = FALSE) +
  labs(tag = "F")

figure <- (p_e | p_f) &
  theme(
    plot.tag = element_text(size = 16, face = "bold", colour = "black"),
    plot.tag.position = c(0.025, 0.965)
  )

# 4. 导出高分辨率预览图与矢量 PDF ---------------------------------------------
ggsave(
  filename = file.path(output_root, "preview.png"),
  plot = figure,
  device = ragg::agg_png,
  width = 9.2,
  height = 4.75,
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(output_root, "figure.pdf"),
  plot = figure,
  device = grDevices::cairo_pdf,
  width = 9.2,
  height = 4.75,
  bg = "white"
)
