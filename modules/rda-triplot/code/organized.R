# 模块：rda-triplot
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "rda-triplot")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 0. 环境与输出 ---------------------------------------------------------
# 从任意工作目录以 Rscript --vanilla 运行。预计算坐标由同目录 example-data.R 生成。
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
script_path <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
stopifnot(length(script_path) == 1L)
root <- dirname(dirname(normalizePath(script_path, winslash = '/', mustWork = TRUE)))
data_dir <- file.path(root, 'data')
width <- 12
height <- 12 * 840 / 1080

# 1. 读入本地 CSV -------------------------------------------------------
sites <- read.csv(file.path(data_dir, 'site-scores.csv'))
species <- read.csv(file.path(data_dir, 'species-scores.csv'))
environment <- read.csv(file.path(data_dir, 'environment-vectors.csv'))
fit <- read.csv(file.path(data_dir, 'environment-fit.csv'))
summary <- read.csv(file.path(data_dir, 'model-summary.csv'))
groups <- c('Reference', 'Year 2', 'Year 5', 'Year 10', 'Year 20')
models <- c('Full', 'Reduced')
stopifnot(setequal(sites$group, groups), setequal(summary$model, models),
          all(fit$r2 >= 0 & fit$r2 <= 1), all(fit$p > 0 & fit$p <= 1))
sites$group <- factor(sites$group, levels = groups)

# 2. 指定版式、样方图例与箭头画法 -----------------------------------------
site_colours <- setNames(c('#F8B6BF', '#A0CBEB', '#BCA7CB', '#F5BE81', '#B7DCAA'), groups)
site_shapes <- setNames(c(16, 17, 15, 18, 8), groups)
species_colour <- '#3C779F'
environment_colour <- '#A35C72'
bar_colour <- '#CFEAF1'
plot_theme <- theme_bw(base_size = 11, base_family = 'serif') +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = '#444444', linewidth = 0.55),
    axis.title = element_text(face = 'bold', size = 11),
    axis.text = element_text(colour = '#1F1F1F', size = 9),
    plot.tag = element_text(family = 'serif', face = 'bold', size = 12),
    plot.margin = margin(8, 12, 6, 8)
  )
# 同一倍率应用于两模型的同类箭头。标签偏移和引线仅用于邻近向量端点。
species$RDA1 <- species$RDA1 * 0.81
species$RDA2 <- species$RDA2 * 0.81
environment$RDA1 <- environment$RDA1 * 0.79
environment$RDA2 <- environment$RDA2 * 0.79
positions <- data.frame(
  variable = c('SWC', 'BD', 'pH', 'SOC', 'TN', 'TP', 'AP', 'AK'),
  dx = c(0.091, -0.005, -0.12, 0.042, -0.083, 0.008, 0.12, 0.07),
  dy = c(0.007, 0.070, 0.026, 0.060, 0.086, 0.116, -0.044, 0.085)
)
label_offset <- match(environment$variable, positions$variable)
stopifnot(!anyNA(label_offset))
environment$label_x <- environment$RDA1 + positions$dx[label_offset]
environment$label_y <- environment$RDA2 + positions$dy[label_offset]
species$label_x <- species$RDA1 + 0.07 * sign(species$RDA1)
species$label_y <- species$RDA2 + 0.04 * sign(species$RDA2)

# 3. 按行绘制全模型与简化模型 ---------------------------------------------
panels <- list()
for (model in models) {
  site_data <- sites[sites$model == model, ]
  species_data <- species[species$model == model, ]
  env_data <- environment[environment$model == model, ]
  model_stats <- summary[summary$model == model, ]
  env_fit <- fit[fit$model == model, ]
  if (model == 'Reduced') {
    env_fit <- env_fit[env_fit$variable %in% env_data$variable, ]
  }
  env_fit$variable <- reorder(env_fit$variable, env_fit$r2)
  env_fit$star <- ifelse(env_fit$p <= 0.05, '*', '')
  plot_tags <- if (model == 'Full') c('(a)', '(b)') else c('(c)', '(d)')
  note <- sprintf('adj. R² = %.3f\nP = %.3f', model_stats$adjusted_r2, model_stats$p)

  ordination <- ggplot(site_data, aes(RDA1, RDA2)) +
    geom_hline(yintercept = 0, colour = 'grey46', linetype = 'dotted', linewidth = 0.52) +
    geom_vline(xintercept = 0, colour = 'grey46', linetype = 'dotted', linewidth = 0.52) +
    stat_ellipse(aes(colour = group), type = 'norm', level = 0.95,
                 linetype = 'dashed', linewidth = 0.57, show.legend = FALSE) +
    geom_point(aes(colour = group, shape = group), size = 2.8, alpha = 0.91) +
    geom_segment(data = species_data, aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
                 inherit.aes = FALSE, colour = species_colour, linewidth = 0.48,
                 arrow = grid::arrow(length = grid::unit(2.1, 'mm'), type = 'closed')) +
    geom_segment(data = env_data, aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
                 inherit.aes = FALSE, colour = environment_colour, linewidth = 0.72,
                 arrow = grid::arrow(length = grid::unit(2.3, 'mm'), type = 'closed')) +
    ggrepel::geom_text_repel(data = species_data, aes(RDA1, RDA2, label = species), inherit.aes = FALSE,
                             colour = species_colour, fontface = 'italic', family = 'serif',
                             size = 3.25, box.padding = 0.22, point.padding = 0.15,
                             min.segment.length = 0.2, segment.alpha = 0.5, max.overlaps = 30, seed = 42) +
    ggrepel::geom_text_repel(data = env_data, aes(RDA1, RDA2, label = variable), inherit.aes = FALSE,
                             colour = environment_colour, fontface = 'bold', family = 'serif',
                             size = 3.55, box.padding = 0.30, point.padding = 0.20,
                             min.segment.length = 0.15, segment.alpha = 0.6, max.overlaps = 30, seed = 42) +
    annotate('text', x = 1.10, y = -0.82, label = note, hjust = 1,
             family = 'serif', size = 3.30, lineheight = 0.94) +
    scale_colour_manual(values = site_colours, name = NULL) +
    scale_shape_manual(values = site_shapes, name = NULL) +
    scale_x_continuous(breaks = seq(-1, 1, 0.5)) +
    scale_y_continuous(breaks = seq(-1, 1, 0.5)) +
    coord_fixed(xlim = c(-1.16, 1.16), ylim = c(-1.03, 1.03), expand = FALSE) +
    labs(x = sprintf('RDA 1 (%.2f%%)', model_stats$axis1_percent),
         y = sprintf('RDA 2 (%.2f%%)', model_stats$axis2_percent), tag = plot_tags[1]) +
    plot_theme +
    theme(panel.grid.major = element_blank(),
          legend.position = 'inside', legend.position.inside = c(0.015, 0.98),
          legend.justification = c(0, 1), legend.background = element_blank(),
          legend.key = element_blank(), legend.text = element_text(size = 8.5, face = 'bold'),
          legend.key.height = grid::unit(3.5, 'mm'), legend.key.width = grid::unit(4, 'mm'))

  # r² 的基线和刻度在两模型中一致。星号为单变量置换 P ≤ 0.05。
  importance <- ggplot(env_fit, aes(r2, variable)) +
    geom_col(width = 0.62, fill = bar_colour) +
    geom_text(aes(x = r2 + 0.023, label = star), hjust = 0,
              family = 'serif', fontface = 'bold', size = 4.0) +
    scale_x_continuous(breaks = seq(0, 1, 0.2), limits = c(0, 1.05),
                       expand = expansion(mult = 0)) +
    scale_y_discrete(expand = expansion(add = 0.52)) +
    labs(x = expression(r^2), y = 'Environmental factor', tag = plot_tags[2]) +
    plot_theme +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = 'grey76', linewidth = 0.32),
          axis.ticks.y = element_blank())
  panels <- c(panels, list(ordination, importance))
}

# 4. 组合与导出 ---------------------------------------------------------
figure <- wrap_plots(panels, nrow = 2, widths = c(1.12, 1))
ggsave(file.path(output_root, "preview.png"), plot = figure, device = ragg::agg_png,
       width = width, height = height, dpi = 300, bg = 'white')
ggsave(file.path(output_root, "figure.pdf"), plot = figure, device = grDevices::cairo_pdf,
       width = width, height = height, bg = 'white')
