# 模块：pseudotime-go-heatmap
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "pseudotime-go-heatmap")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 1. 环境设置与路径定位 -------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(grid)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0L) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE))
} else {
  file.path(getwd(), "code")
}
root <- dirname(script_dir)
data_dir <- file.path(root, "data")

# 2. 读取拟时序表达矩阵、簇信息与 GO 富集条目 ---------------------------------
expr_df <- read.csv(file.path(data_dir, "expression.csv"), stringsAsFactors = FALSE)
meta_df <- read.csv(file.path(data_dir, "cluster_meta.csv"), stringsAsFactors = FALSE)
go_df <- read.csv(file.path(data_dir, "go_terms.csv"), stringsAsFactors = FALSE)

stopifnot(
  nrow(expr_df) > 0L,
  nrow(meta_df) == 3L,
  nrow(go_df) > 0L
)

meta_df <- meta_df[order(meta_df$cluster), ]
go_df <- go_df[order(go_df$cluster, go_df$term_order), ]

# 3. 设定三列对齐版面坐标与蓝-青-黄-红平滑色带 --------------------------------
# 参考图三簇粉彩色板（淡杏黄、淡青绿、淡粉红）
cluster_fills <- c("1" = "#FCEFD4", "2" = "#D9EAE0", "3" = "#F7DADA")

# 参考图连续拟时序表达色带（深蓝 -> 亮蓝青 -> 青绿 -> 明黄 -> 橘红 -> 深红）
heat_ramp <- grDevices::colorRampPalette(
  c("#173B94", "#277BC8", "#4BB3C5", "#8ED08E", "#F5DC42", "#F27E1E", "#BE171E")
)
heat_colors <- heat_ramp(256L)

# 根据各簇基因数量按比例计算每条带的精确纵向范围，中间留出洁净白缝
total_genes <- sum(meta_df$gene_count)
strip_gap <- 0.24
total_strip_h <- 4.65
y_top_start <- 5.20

meta_df$height <- total_strip_h * (meta_df$gene_count / total_genes)
meta_df$ymax <- NA_real_
meta_df$ymin <- NA_real_
curr_y <- y_top_start
for (i in seq_len(nrow(meta_df))) {
  meta_df$ymax[i] <- curr_y
  meta_df$ymin[i] <- curr_y - meta_df$height[i]
  curr_y <- meta_df$ymin[i] - strip_gap
}
meta_df$ymid <- 0.5 * (meta_df$ymin + meta_df$ymax)
meta_df$fill_hex <- unname(cluster_fills[as.character(meta_df$cluster)])

# 三列与右侧图例的横向坐标范围
x_left_min <- 0.00
x_left_max <- 2.25
x_heat_min <- 2.40
x_heat_max <- 5.75
x_go_min   <- 5.90
x_go_max   <- 10.65
x_cb_min   <- 11.15
x_cb_max   <- 11.45

y_rule <- y_top_start + 0.24
y_header <- y_top_start + 0.58

# 将每个簇的表达矩阵转为平滑光栅颜色矩阵（annotation_raster 直接精确贴合条带边界）
z_lim <- c(-2.0, 2.0)
map_z_to_hex <- function(z_mat) {
  scaled <- (pmax(pmin(z_mat, z_lim[2]), z_lim[1]) - z_lim[1]) / diff(z_lim)
  idx <- pmax(1L, pmin(length(heat_colors), round(scaled * (length(heat_colors) - 1L)) + 1L))
  matrix(heat_colors[idx], nrow = nrow(z_mat), ncol = ncol(z_mat))
}

raster_list <- vector("list", nrow(meta_df))
for (i in seq_len(nrow(meta_df))) {
  cl <- meta_df$cluster[i]
  sub_e <- expr_df[expr_df$cluster == cl, , drop = FALSE]
  genes_u <- unique(sub_e$row_order[order(sub_e$row_order)])
  pt_u <- sort(unique(sub_e$pseudotime))
  sub_e <- sub_e[order(sub_e$row_order, sub_e$pseudotime), ]
  z_mat <- matrix(sub_e$z_score, nrow = length(genes_u), ncol = length(pt_u), byrow = TRUE)
  raster_list[[i]] <- map_z_to_hex(z_mat)
}

# 构造各簇左列基因卡片文字与右列 GO 条目文字坐标
go_label_list <- vector("list", nrow(meta_df))
for (i in seq_len(nrow(meta_df))) {
  cl <- meta_df$cluster[i]
  sub_g <- go_df[go_df$cluster == cl, , drop = FALSE]
  n_t <- nrow(sub_g)
  pad_y <- min(0.24, meta_df$height[i] * 0.20)
  ys <- if (n_t == 1L) meta_df$ymid[i] else seq(meta_df$ymax[i] - pad_y, meta_df$ymin[i] + pad_y, length.out = n_t)
  go_label_list[[i]] <- data.frame(
    x = x_go_min + 0.16,
    y = ys,
    label = sub_g$go_term,
    stringsAsFactors = FALSE
  )
}
go_labels_df <- do.call(rbind, go_label_list)

# 右侧连续色标光栅与离散 Cluster 图例数据
cb_ymax <- meta_df$ymax[1] - 0.05
cb_ymin <- meta_df$ymin[2] + 0.72
cb_raster <- matrix(rev(heat_colors), ncol = 1L)

leg_y_top <- meta_df$ymin[2] + 0.02
leg_swatches <- data.frame(
  xmin = rep(x_cb_min - 0.25, 3L),
  xmax = rep(x_cb_min + 0.05, 3L),
  ymax = leg_y_top - c(0.32, 0.68, 1.04),
  ymin = leg_y_top - c(0.60, 0.96, 1.32),
  label_x = rep(x_cb_min + 0.16, 3L),
  label_y = leg_y_top - c(0.46, 0.82, 1.18),
  label = meta_df$cluster_label,
  fill_hex = meta_df$fill_hex,
  stringsAsFactors = FALSE
)

# 4. 组装单画布三列对齐拟时序热图 ---------------------------------------------
p <- ggplot() +
  # 左侧 Cluster genes 粉彩卡片与右侧 GO 粉彩卡片
  geom_rect(
    data = meta_df,
    aes(xmin = x_left_min, xmax = x_left_max, ymin = ymin, ymax = ymax, fill = fill_hex),
    colour = NA
  ) +
  geom_rect(
    data = meta_df,
    aes(xmin = x_go_min, xmax = x_go_max, ymin = ymin, ymax = ymax, fill = fill_hex),
    colour = NA
  )

# 中间连续平滑拟时序热图三条带（精确对齐左右卡片上下边界）
for (i in seq_len(nrow(meta_df))) {
  p <- p + annotation_raster(
    raster_list[[i]],
    xmin = x_heat_min,
    xmax = x_heat_max,
    ymin = meta_df$ymin[i],
    ymax = meta_df$ymax[i],
    interpolate = TRUE
  )
}

# 左侧卡片标题（ClusterX (n = XX) 加粗且 n 斜体）与斜体代表基因
card_title_expr <- sprintf(
  "bold('%s ('*italic('n')*' = %d)')",
  meta_df$cluster_label,
  meta_df$gene_count
)

p <- p +
  geom_text(
    data = meta_df,
    aes(x = 0.5 * (x_left_min + x_left_max), y = ymid + 0.34),
    label = card_title_expr,
    parse = TRUE,
    size = 4.15,
    colour = "#111111"
  ) +
  geom_text(
    data = meta_df,
    aes(x = 0.5 * (x_left_min + x_left_max), y = ymid - 0.04, label = rep_genes_line1),
    size = 3.85,
    fontface = "italic",
    colour = "#1A1A1A"
  ) +
  geom_text(
    data = meta_df,
    aes(x = 0.5 * (x_left_min + x_left_max), y = ymid - 0.38, label = rep_genes_line2),
    size = 3.85,
    fontface = "italic",
    colour = "#1A1A1A"
  ) +
  # 右侧 GO 条目左对齐清晰文字
  geom_text(
    data = go_labels_df,
    aes(x = x, y = y, label = label),
    hjust = 0,
    vjust = 0.5,
    size = 3.9,
    colour = "#111111"
  ) +
  # 三列顶部标题、左右细黑横线与中间灰色右向拟时序箭头
  annotate("text", x = -0.22, y = y_header + 0.12, label = "f", size = 6.2, fontface = "bold", colour = "black", hjust = 0) +
  annotate("text", x = 0.5 * (x_left_min + x_left_max), y = y_header, label = "Cluster genes", size = 4.35, fontface = "bold", colour = "#111111") +
  annotate("text", x = 0.5 * (x_heat_min + x_heat_max), y = y_header, label = "Pseudotime trajectory", size = 4.35, fontface = "bold", colour = "#111111") +
  annotate("text", x = 0.5 * (x_go_min + x_go_max), y = y_header, label = "Enriched GO biological process items", size = 4.35, fontface = "bold", colour = "#111111") +
  annotate("segment", x = x_left_min, xend = x_left_max, y = y_rule, yend = y_rule, colour = "#222222", linewidth = 0.55) +
  annotate(
    "segment",
    x = x_heat_min,
    xend = x_heat_max,
    y = y_rule,
    yend = y_rule,
    colour = "#969696",
    linewidth = 0.85,
    arrow = grid::arrow(type = "closed", length = unit(0.22, "cm"), angle = 26)
  ) +
  annotate("segment", x = x_go_min, xend = x_go_max, y = y_rule, yend = y_rule, colour = "#222222", linewidth = 0.55) +
  # 右侧 Relative expression 连续色标
  annotation_raster(
    cb_raster,
    xmin = x_cb_min,
    xmax = x_cb_max,
    ymin = cb_ymin,
    ymax = cb_ymax,
    interpolate = TRUE
  ) +
  annotate(
    "text",
    x = x_cb_min - 0.18,
    y = 0.5 * (cb_ymin + cb_ymax),
    label = "Relative expression",
    angle = 90,
    size = 4.1,
    fontface = "bold",
    colour = "#111111"
  ) +
  annotate("text", x = x_cb_max + 0.10, y = cb_ymax - 0.08, label = "High", hjust = 0, vjust = 1, size = 3.85, colour = "#111111") +
  annotate("text", x = x_cb_max + 0.10, y = cb_ymin + 0.08, label = "Low", hjust = 0, vjust = 0, size = 3.85, colour = "#111111") +
  # 右侧底部 Cluster 离散色块图例
  annotate("text", x = x_cb_min - 0.25, y = leg_y_top - 0.06, label = "Cluster", hjust = 0, vjust = 0.5, size = 4.2, fontface = "bold", colour = "#111111") +
  geom_rect(
    data = leg_swatches,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill_hex),
    colour = NA
  ) +
  geom_text(
    data = leg_swatches,
    aes(x = label_x, y = label_y, label = label),
    hjust = 0,
    vjust = 0.5,
    size = 3.9,
    colour = "#111111"
  ) +
  scale_fill_identity() +
  coord_cartesian(xlim = c(-0.28, 12.35), ylim = c(min(meta_df$ymin) - 0.18, y_header + 0.34), expand = FALSE, clip = "off") +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(t = 6, r = 8, b = 6, l = 6)
  )

# 5. 导出高分辨率预览图与矢量 PDF ---------------------------------------------
ggsave(
  filename = file.path(output_root, "preview.png"),
  plot = p,
  device = ragg::agg_png,
  width = 11.4,
  height = 4.55,
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(output_root, "figure.pdf"),
  plot = p,
  device = grDevices::cairo_pdf,
  width = 11.4,
  height = 4.55,
  bg = "white"
)
