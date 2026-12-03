# 模块：genomic-coverage-tracks
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "genomic-coverage-tracks")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 1. 加载绘图包并定位输入输出目录
library(ggplot2)
library(dplyr)
library(patchwork)
library(scales)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE))
} else {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}
root <- dirname(script_dir)
data_dir <- file.path(root, "data")

# 2. 读取所有轨道数据并锁定统一基因组坐标与细胞类型顺序
cov_df   <- read.csv(file.path(data_dir, "coverage_tracks.csv"), stringsAsFactors = FALSE)
expr_df  <- read.csv(file.path(data_dir, "gene_expression.csv"), stringsAsFactors = FALSE)
frag_df  <- read.csv(file.path(data_dir, "fragment_tiles.csv"), stringsAsFactors = FALSE)
exons_df <- read.csv(file.path(data_dir, "gene_annotations.csv"), stringsAsFactors = FALSE)
peaks_df <- read.csv(file.path(data_dir, "peaks.csv"), stringsAsFactors = FALSE)
links_df <- read.csv(file.path(data_dir, "cis_links.csv"), stringsAsFactors = FALSE)

cell_levels <- unique(cov_df$cell_type)
cov_df$cell_type  <- factor(cov_df$cell_type, levels = cell_levels)
expr_df$cell_type <- factor(expr_df$cell_type, levels = cell_levels)
frag_df$cell_type <- factor(frag_df$cell_type, levels = cell_levels)

# Signac 默认风格高区分度 10 色离散色板（从珊瑚红过渡到玫瑰粉）
cell_palette <- setNames(scales::hue_pal(l = 62, c = 105)(length(cell_levels)), cell_levels)

x_limits <- c(86784500, 86808500)
x_breaks <- seq(86785000, 86805000, by = 5000)

# 3. 轨道 1（左）：多细胞类型归一化染色质覆盖度曲线
p_cov <- ggplot(cov_df, aes(x = position, y = signal, fill = cell_type)) +
  geom_area(colour = NA, alpha = 0.92) +
  geom_hline(yintercept = 0, colour = "#8C8C8C", linewidth = 0.30) +
  facet_wrap(~cell_type, ncol = 1, strip.position = "left") +
  scale_fill_manual(values = cell_palette, guide = "none") +
  scale_x_continuous(limits = x_limits, breaks = x_breaks, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 195), breaks = c(60, 140), expand = c(0, 0)) +
  labs(x = NULL, y = "Normalized signal\n(range 0 - 190)") +
  theme_classic(base_size = 9.5) +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, hjust = 0.5, vjust = 0.5, size = 8.4, colour = "#1A1A1A"),
    panel.spacing.y = unit(0.06, "lines"),
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank(),
    axis.line.y = element_line(colour = "#1A1A1A", linewidth = 0.55),
    axis.ticks.y = element_line(colour = "#1A1A1A", linewidth = 0.45),
    axis.ticks.length.y = unit(0.10, "cm"),
    axis.text.y = element_blank(),
    axis.title.y = element_text(size = 9.8, colour = "#111111", margin = margin(r = 6)),
    plot.margin = margin(t = 12, r = 4, b = 3, l = 4)
  )

# 4. 轨道 1（右）：与覆盖度逐行对齐的基因表达水平小提琴图
p_expr <- ggplot(expr_df, aes(x = expression, y = 0, fill = cell_type)) +
  geom_violin(
    orientation = "y", scale = "width", width = 0.78,
    colour = "#1A1A1A", linewidth = 0.32, trim = TRUE
  ) +
  facet_wrap(~cell_type, ncol = 1, strip.position = "right") +
  scale_fill_manual(values = cell_palette, guide = "none") +
  scale_x_continuous(limits = c(0, 3.05), breaks = c(0, 1, 2, 3), expand = c(0.02, 0)) +
  scale_y_continuous(limits = c(-0.5, 0.5), expand = c(0, 0)) +
  labs(title = "CD8A", x = "Expression", y = NULL) +
  theme_classic(base_size = 9.5) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 8.8, face = "italic", colour = "#111111", margin = margin(b = 2)),
    strip.background = element_blank(),
    strip.text = element_blank(),
    panel.spacing.y = unit(0.06, "lines"),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.line.x = element_line(colour = "#1A1A1A", linewidth = 0.55),
    axis.ticks.x = element_line(colour = "#1A1A1A", linewidth = 0.45),
    axis.text.x = element_text(size = 8.0, colour = "#1A1A1A"),
    axis.title.x = element_text(size = 8.4, colour = "#111111", margin = margin(t = 2)),
    plot.margin = margin(t = 0, r = 6, b = 3, l = 2)
  )

# 5. 轨道 2（左）：单细胞片段稀疏瓦片图（Fragments）
frag_colors <- c(
  "0" = "#FFFFFF",
  "1" = "#F3D3CF",
  "2" = "#E3A7A0",
  "3" = "#CF7A71",
  "4" = "#B44E45",
  "5" = "#8E2821",
  "6" = "#640D08"
)

frag_df$count_bin <- factor(as.character(frag_df$fragment_count), levels = as.character(0:6))

p_tile <- ggplot(frag_df, aes(x = bin_center, y = cell_rank, fill = count_bin)) +
  geom_tile(width = 240, height = 1.2) +
  geom_hline(yintercept = 0.5, colour = "#9A9A9A", linewidth = 0.28) +
  facet_wrap(~cell_type, ncol = 1, strip.position = "left") +
  scale_fill_manual(values = frag_colors, drop = FALSE, guide = "none") +
  scale_x_continuous(limits = x_limits, breaks = x_breaks, expand = c(0, 0)) +
  scale_y_reverse(limits = c(61, 0), breaks = c(10, 30, 50), expand = c(0, 0)) +
  labs(x = NULL, y = "Fragments (60 cells)") +
  theme_classic(base_size = 9.5) +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, hjust = 0.5, vjust = 0.5, size = 8.4, colour = "#1A1A1A"),
    panel.spacing.y = unit(0.08, "lines"),
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank(),
    axis.line.y = element_line(colour = "#1A1A1A", linewidth = 0.55),
    axis.ticks.y = element_line(colour = "#1A1A1A", linewidth = 0.45),
    axis.ticks.length.y = unit(0.10, "cm"),
    axis.text.y = element_blank(),
    axis.title.y = element_text(size = 9.8, colour = "#111111", margin = margin(r = 6)),
    plot.margin = margin(t = 6, r = 4, b = 4, l = 4)
  )

# 轨道 2（右）：独立的 Fragment count 离散图例面板，确保左列轨道宽度严格对齐
leg_frag_df <- data.frame(
  level = factor(as.character(0:6), levels = rev(as.character(0:6))),
  y = seq_len(7)
)
p_leg_frag <- ggplot(leg_frag_df, aes(x = 0, y = level, fill = level)) +
  geom_tile(width = 0.28, height = 0.94, colour = "#E0E0E0", linewidth = 0.20) +
  geom_text(aes(x = 0.24, label = as.character(level)), hjust = 0, size = 2.85, colour = "#1A1A1A") +
  annotate("text", x = -0.14, y = 7.75, label = "Fragment\ncount", hjust = 0, vjust = 0, size = 2.95, lineheight = 1.08, colour = "#111111") +
  scale_fill_manual(values = frag_colors, guide = "none") +
  scale_x_continuous(limits = c(-0.22, 0.95), expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = c(1.6, 2.5))) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(t = 22, r = 4, b = 22, l = 4))

# 6. 轨道 3：基因结构外显子与负链方向箭头（Genes）
gene_start <- min(exons_df$start)
gene_end <- max(exons_df$end)
gene_mid <- (gene_start + gene_end) / 2

# 沿内含子方向等距放置向左箭头（负链 <-）
arrow_xs <- seq(gene_start + 1700, gene_end - 900, by = 780)
# 避开外显子区间以免与外显子块重叠
in_exon <- vapply(arrow_xs, function(x) any(x >= exons_df$start - 360 & x <= exons_df$end + 200), logical(1))
arrow_df <- data.frame(x = arrow_xs[!in_exon])

exons_df <- exons_df %>%
  mutate(
    ymin = ifelse(feature == "exon", -0.22, -0.14),
    ymax = ifelse(feature == "exon",  0.22,  0.14)
  )

p_genes <- ggplot() +
  geom_segment(
    aes(x = gene_start, xend = gene_end, y = 0, yend = 0),
    colour = "#0A1A7A", linewidth = 0.85
  ) +
  # 负链方向折线箭头 (<)
  geom_segment(
    data = arrow_df,
    aes(x = x + 310, xend = x, y = 0.11, yend = 0),
    colour = "#0A1A7A", linewidth = 0.55, lineend = "round"
  ) +
  geom_segment(
    data = arrow_df,
    aes(x = x + 310, xend = x, y = -0.11, yend = 0),
    colour = "#0A1A7A", linewidth = 0.55, lineend = "round"
  ) +
  geom_rect(
    data = exons_df,
    aes(xmin = start, xmax = end, ymin = ymin, ymax = ymax),
    fill = "#0A1A7A", colour = "#0A1A7A", linewidth = 0.25
  ) +
  annotate(
    "text", x = gene_mid, y = 0.56, label = "CD8A",
    size = 3.1, fontface = "italic", colour = "#111111"
  ) +
  scale_x_continuous(limits = x_limits, breaks = x_breaks, expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.48, 0.85), expand = c(0, 0)) +
  labs(x = NULL, y = "Genes") +
  theme_classic(base_size = 9.5) +
  theme(
    axis.line.x = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.line.y = element_line(colour = "#1A1A1A", linewidth = 0.55),
    axis.title.y = element_text(size = 9.8, colour = "#111111", margin = margin(r = 6)),
    plot.margin = margin(t = 5, r = 4, b = 3, l = 4)
  )

# 7. 轨道 4：开放染色质峰区间条带（Peaks）
p_peaks <- ggplot(peaks_df) +
  geom_rect(
    aes(xmin = start, xmax = end, ymin = -0.32, ymax = 0.32),
    fill = "#636363", colour = NA
  ) +
  scale_x_continuous(limits = x_limits, breaks = x_breaks, expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.65, 0.65), expand = c(0, 0)) +
  labs(x = NULL, y = "Peaks") +
  theme_classic(base_size = 9.5) +
  theme(
    axis.line.x = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.line.y = element_line(colour = "#1A1A1A", linewidth = 0.55),
    axis.title.y = element_text(size = 9.8, colour = "#111111", margin = margin(r = 6)),
    plot.margin = margin(t = 2, r = 4, b = 3, l = 4)
  )

# 8. 轨道 5：顺式调控连接弧（Links）与独立 score 色标
links_df <- links_df %>% arrange(score)
max_span <- max(links_df$end - links_df$start)
arc_df <- do.call(rbind, lapply(seq_len(nrow(links_df)), function(i) {
  row <- links_df[i, ]
  t_seq <- seq(0, pi, length.out = 120)
  mid_x <- (row$start + row$end) / 2
  half_w <- (row$end - row$start) / 2
  depth <- 0.28 + 0.68 * ((row$end - row$start) / max_span)
  data.frame(
    link_id = factor(row$link_id, levels = links_df$link_id),
    x = mid_x - half_w * cos(t_seq),
    y = -depth * sin(t_seq),
    score = row$score,
    stringsAsFactors = FALSE
  )
}))

p_links <- ggplot(arc_df, aes(x = x, y = y, group = link_id, colour = score)) +
  geom_hline(yintercept = 0, colour = "#BDBDBD", linewidth = 0.45) +
  geom_path(linewidth = 0.98, lineend = "round") +
  scale_colour_gradientn(
    colours = c("#DCDCDC", "#7D7DEF", "#1212F0"),
    limits = c(0, 1), guide = "none"
  ) +
  scale_x_continuous(
    limits = x_limits, breaks = x_breaks,
    labels = function(x) format(x, scientific = FALSE, trim = TRUE),
    expand = c(0, 0)
  ) +
  scale_y_continuous(limits = c(-1.04, 0.06), expand = c(0, 0)) +
  labs(x = "chr2 position (bp)", y = "Links") +
  theme_classic(base_size = 9.5) +
  theme(
    axis.line.x = element_line(colour = "#1A1A1A", linewidth = 0.60),
    axis.ticks.x = element_line(colour = "#1A1A1A", linewidth = 0.48),
    axis.text.x = element_text(size = 8.6, colour = "#1A1A1A", margin = margin(t = 3)),
    axis.title.x = element_text(size = 10.2, colour = "#111111", margin = margin(t = 5)),
    axis.line.y = element_line(colour = "#1A1A1A", linewidth = 0.55),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.title.y = element_text(size = 9.8, colour = "#111111", margin = margin(r = 6)),
    plot.margin = margin(t = 3, r = 4, b = 6, l = 4)
  )

# 右侧独立 score 连续色条面板（紧凑放置于底部轨道右侧）
score_grid <- data.frame(val = seq(0.005, 0.995, length.out = 100))
p_leg_score <- ggplot(score_grid, aes(x = 0, y = val, fill = val)) +
  geom_tile(width = 0.26, height = 0.012) +
  annotate("segment", x = -0.13, xend = -0.07, y = c(0.0, 0.5, 1.0), yend = c(0.0, 0.5, 1.0), colour = "#FFFFFF", linewidth = 0.35) +
  annotate("segment", x = 0.07, xend = 0.13, y = c(0.0, 0.5, 1.0), yend = c(0.0, 0.5, 1.0), colour = "#FFFFFF", linewidth = 0.35) +
  annotate("text", x = 0.24, y = c(0.0, 0.5, 1.0), label = c("0.0", "0.5", "1.0"), hjust = 0, size = 2.85, colour = "#1A1A1A") +
  annotate("text", x = -0.13, y = 1.15, label = "score", hjust = 0, vjust = 0, size = 3.0, colour = "#111111") +
  scale_fill_gradientn(colours = c("#DCDCDC", "#7D7DEF", "#1212F0"), limits = c(0, 1), guide = "none") +
  scale_x_continuous(limits = c(-0.22, 0.95), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.95, 1.55), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(t = 6, r = 4, b = 12, l = 4))

# 9. 使用 patchwork 2 列布局严格对齐 5 层基因组轨道与右侧表达/图例列
layout_design <- "
AB
CD
EG
FG
HG
"

figure <- wrap_plots(
  A = p_cov,
  B = p_expr,
  C = p_tile,
  D = p_leg_frag,
  E = p_genes,
  F = p_peaks,
  G = p_leg_score,
  H = p_links,
  design = layout_design,
  widths = c(8.4, 1.35),
  heights = c(4.3, 3.2, 0.95, 0.52, 1.35)
) +
  plot_annotation(theme = theme(plot.margin = margin(6, 8, 6, 6)))

ggsave(
  file.path(output_root, "preview.png"),
  plot = figure, device = ragg::agg_png,
  width = 8.4, height = 10.8, dpi = 300, bg = "white"
)
ggsave(
  file.path(output_root, "figure.pdf"),
  plot = figure, device = grDevices::cairo_pdf,
  width = 8.4, height = 10.8, bg = "white"
)
