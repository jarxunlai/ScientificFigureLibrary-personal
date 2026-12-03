# 模块：nmf-program-similarity
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "nmf-program-similarity")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# ==============================================================================
# 02-nmf-program-similarity: NMF 转录程序 Jaccard 相似性热图与元程序功能注释目录
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(viridisLite)
  library(ragg)
})

# 1. 解析脚本目录与输入输出路径 ------------------------------------------------
resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(),
                winslash = "/", mustWork = FALSE)
}

script_dir <- resolve_script_dir()
root    <- dirname(script_dir)
data_dir   <- file.path(root, "data")
png_path   <- file.path(output_root, "preview.png")
pdf_path   <- file.path(output_root, "figure.pdf")

# 2. 读取相似性矩阵与分层注释表 ------------------------------------------------
sim_raw           <- read_csv(file.path(data_dir, "jaccard_similarity_matrix.csv"), show_col_types = FALSE)
mp_blocks         <- read_csv(file.path(data_dir, "mp_blocks.csv"), show_col_types = FALSE)
group_blocks      <- read_csv(file.path(data_dir, "group_blocks.csv"), show_col_types = FALSE)
sublineage_blocks <- read_csv(file.path(data_dir, "sublineage_blocks.csv"), show_col_types = FALSE)
mp_annotations    <- read_csv(file.path(data_dir, "mp_annotations.csv"), show_col_types = FALSE)

sim_mat <- as.matrix(sim_raw[, -1, drop = FALSE])
n_prog  <- nrow(sim_mat)
stopifnot(n_prog == ncol(sim_mat))

# 3. 构造 magma 风格相似性色带与高分辨率热图光栅 -------------------------------
# 使用反转 magma 主体（浅奶油黄 -> 暖杏色 -> 珊瑚粉 -> 梅红紫 -> 深靛紫），
# 并通过分段位置映射让背景极低值保持洁净纯白、色条底部呈浅奶油黄
magma_rev <- rev(viridisLite::magma(256))
anchor_vals <- c(0.0, 1.4, 3.2, 7.0, 11.5, 16.0, 20.5, 25.0)
anchor_cols <- c(
  "#FFFFFF",      # 0.0: 洁净纯白背景
  "#FFFFFF",      # 1.4: 过滤单基因偶发重叠
  magma_rev[6],   # 3.2: 浅奶油黄（对应色条底端）
  magma_rev[42],  # 7.0: 柔和暖杏色
  magma_rev[92],  # 11.5: 珊瑚鲑粉
  magma_rev[142], # 16.0: 玫瑰品红
  magma_rev[182], # 20.5: 深梅紫
  magma_rev[210]  # 25.0: 深靛紫（不发黑）
)

map_jaccard_to_hex <- function(vals, breaks = anchor_vals, cols = anchor_cols) {
  v <- pmin(pmax(vals, breaks[1]), breaks[length(breaks)])
  rgb_anchors <- grDevices::col2rgb(cols)
  idx <- findInterval(v, breaks, rightmost.closed = TRUE)
  idx <- pmin(pmax(idx, 1L), length(breaks) - 1L)
  t_frac <- (v - breaks[idx]) / (breaks[idx + 1L] - breaks[idx])

  r <- rgb_anchors[1, idx] + t_frac * (rgb_anchors[1, idx + 1L] - rgb_anchors[1, idx])
  g <- rgb_anchors[2, idx] + t_frac * (rgb_anchors[2, idx + 1L] - rgb_anchors[2, idx])
  b <- rgb_anchors[3, idx] + t_frac * (rgb_anchors[3, idx + 1L] - rgb_anchors[3, idx])

  grDevices::rgb(r, g, b, maxColorValue = 255)
}

heatmap_raster <- matrix(map_jaccard_to_hex(as.vector(sim_mat)), nrow = n_prog, ncol = n_prog)

# 构造色条光栅（从 25 渐变至 2.8，底端与原图浅奶油黄色标一致）
cb_min_val <- 2.8
cb_max_val <- 25.0
cb_vals <- seq(cb_max_val, cb_min_val, length.out = 220L)
colorbar_raster <- matrix(map_jaccard_to_hex(cb_vals), nrow = length(cb_vals), ncol = 1L)

# 4. 计算归一化 [0, 1] 坐标系下的嵌套对角框线与引线几何 ------------------------
to_rect_coords <- function(df, n_total) {
  df %>%
    mutate(
      xmin = (start_idx - 1) / n_total,
      xmax = end_idx / n_total,
      ymax = 1 - (start_idx - 1) / n_total,
      ymin = 1 - end_idx / n_total,
      xmid = (xmin + xmax) / 2,
      ymid = (ymin + ymax) / 2
    )
}

mp_rect_df   <- to_rect_coords(mp_blocks, n_prog)
sub_rect_df  <- to_rect_coords(sublineage_blocks, n_prog)
grp_rect_df  <- to_rect_coords(group_blocks, n_prog)

# 读取特定超类的精确边界，用于正交引线精准锚定
g_box <- function(id) grp_rect_df %>% filter(group_id == id) %>% slice(1)
b5  <- g_box(5)
b6  <- g_box(6)
b7  <- g_box(7)
b8  <- g_box(8)
b9  <- g_box(9)
b10 <- g_box(10)

# 编号黑色圆徽（1..11）位置与文字标签配置
badges_df <- tribble(
  ~group_id, ~bx,   ~by,    ~lx,    ~ly,    ~hjust, ~vjust, ~label,
  1L,        0.398,  0.945,  0.432,  0.945,  0,      0.5,   "Cell cycle\n(MP1\u20134)",
  2L,        0.525,  0.710,  0.559,  0.710,  0,      0.5,   "Stress or hypoxia\n(MP5\u20137)",
  3L,        0.614,  0.525,  0.648,  0.525,  0,      0.5,   "Protein reg.\n(MP8\u201311)",
  4L,        0.706,  0.420,  0.740,  0.420,  0,      0.5,   "Mesenchymal\n(MP12\u201316)",
  5L,        0.545,  0.220,  0.511,  0.220,  1,      0.5,   "Interferon and MHC II\n(MP17 and MP18)",
  6L,        0.680,  0.115,  0.646,  0.115,  1,      0.5,   "Senescence\n(MP19)",
  7L,        1.010,  0.495,  1.044,  0.495,  0,      0.5,   "Oncogenic\n(MP20)",
  8L,        1.010,  0.355,  1.044,  0.355,  0,      0.5,   "Respiration\n(MP21)",
  9L,        1.010,  0.235,  1.044,  0.235,  0,      0.5,   "Secreted\n(MP22 and MP23)",
  10L,       0.882, -0.072,  0.916, -0.072,  0,      0.5,   "Cilia\n(MP24)",
  11L,       1.010,  0.125,  1.014,  0.088,  0,      1.0,   "Lineage related\n(Neural MP25\u201329)\n(Other MP30\u201332)\n(Haemat. MP33\u201337)"
)

# 折线正交引线坐标（编号 5, 6, 7, 8, 9, 10）
leaders_df <- bind_rows(
  # 5: 徽标右侧 -> 向右 -> 向上连至 MP17-18 框底边
  tibble(id = "L5", x = c(0.568, b5$xmid, b5$xmid), y = c(0.220, 0.220, b5$ymin)),
  # 6: 徽标右侧 -> 向右 -> 向上连至 MP19 框底边
  tibble(id = "L6", x = c(0.703, b6$xmid, b6$xmid), y = c(0.115, 0.115, b6$ymin)),
  # 7: MP20 框顶边 -> 向上 -> 向右 -> 向上 -> 向右连至右侧徽标 7
  tibble(id = "L7", x = c(b7$xmid, b7$xmid, 0.946, 0.946, 0.990),
         y = c(b7$ymax, 0.318, 0.318, 0.495, 0.495)),
  # 8: MP21 框顶边 -> 向上 -> 向右 -> 向上 -> 向右连至右侧徽标 8
  tibble(id = "L8", x = c(b8$xmid, b8$xmid, 0.972, 0.972, 0.990),
         y = c(b8$ymax, 0.282, 0.282, 0.355, 0.355)),
  # 9: MP22-23 框顶边 -> 向上 -> 向右 -> 向上 -> 向右连至右侧徽标 9
  tibble(id = "L9", x = c(b9$xmid, b9$xmid, 0.942, 0.942, 0.990),
         y = c(b9$ymax, 0.178, 0.178, 0.235, 0.235)),
  # 10: MP24 框左边 -> 略向左 -> 垂直向下 -> 向右连至下方徽标 10
  tibble(id = "L10", x = c(b10$xmin, 0.838, 0.838, 0.859),
         y = c(b10$ymid, b10$ymid, -0.072, -0.072))
)

# 色条刻度与位置（向右留足与热图边框之间的留白，避免标题贴边）
cb_xmin <- 1.118
cb_xmax <- 1.150
cb_ymin <- 0.678
cb_ymax <- 0.903
cb_ticks <- tibble(
  val = c(5, 10, 15, 20, 25),
  y = cb_ymin + (val - cb_min_val) / (cb_max_val - cb_min_val) * (cb_ymax - cb_ymin)
)

# 5. 准备右侧三栏 MP 功能注释目录坐标 ------------------------------------------
divider_x <- 1.326
col_x_map <- c(`1` = 1.360, `2` = 1.755, `3` = 2.020)
annot_plot_df <- mp_annotations %>%
  mutate(
    x = col_x_map[as.character(col_id)],
    y = 0.912 - (row_order - 1) * 0.0332,
    fontface = case_when(
      entry_type == "category"   ~ "bold",
      entry_type == "sublineage" ~ "bold.italic",
      TRUE                       ~ "plain"
    )
  )

# 6. 组装整图并导出 PNG 与 PDF -------------------------------------------------
x_axis_expr <- bquote("NMF programs (" * italic("n") * " = " * .(n_prog) * ")")

final_plot <- ggplot() +
  # 6.1 对称 Jaccard 相似性热图主体
  annotation_raster(heatmap_raster, xmin = 0, xmax = 1, ymin = 0, ymax = 1, interpolate = FALSE) +
  annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = NA, color = "#111111", linewidth = 0.45) +

  # 6.2 对角嵌套虚线框（红色单 MP -> 蓝色 Lineage 子类 -> 黑色功能超类）
  geom_rect(
    data = mp_rect_df,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = NA, color = "#D62728", linetype = "dashed", linewidth = 0.34
  ) +
  geom_rect(
    data = sub_rect_df,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = NA, color = "#24549A", linetype = "dashed", linewidth = 0.55
  ) +
  geom_rect(
    data = grp_rect_df,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = NA, color = "#111111", linetype = "dashed", linewidth = 0.72
  ) +

  # 6.3 正交黑色引线与编号黑色圆形徽标（1..11）
  geom_path(
    data = leaders_df,
    aes(x = x, y = y, group = id),
    color = "#111111", linewidth = 0.42
  ) +
  geom_point(
    data = badges_df,
    aes(x = bx, y = by),
    shape = 21, size = 5.4, fill = "#000000", color = "#000000", stroke = 0
  ) +
  geom_text(
    data = badges_df,
    aes(x = bx, y = by, label = group_id),
    color = "white", fontface = "bold", size = 2.95, family = "sans"
  ) +
  geom_text(
    data = badges_df,
    aes(x = lx, y = ly, label = label, hjust = hjust, vjust = vjust),
    color = "#111111", size = 2.95, lineheight = 1.05, family = "sans"
  ) +

  # 6.4 热图坐标轴标题与左下角 Unassigned 脚注
  annotate(
    "text", x = -0.036, y = 0.50, label = "NMF programs",
    angle = 90, hjust = 0.5, vjust = 0.5, size = 3.55, color = "#111111", family = "sans"
  ) +
  annotate(
    "text", x = 0.50, y = -0.048, label = deparse(x_axis_expr), parse = TRUE,
    hjust = 0.5, vjust = 0.5, size = 3.55, color = "#111111", family = "sans"
  ) +
  annotate(
    "text", x = 0.00, y = -0.032, label = "*Unassigned\n(MP38\u201341)",
    hjust = 0, vjust = 1, size = 3.15, lineheight = 1.05, color = "#111111", family = "sans"
  ) +

  # 6.5 热图右上侧 Jaccard 相似性色标
  annotation_raster(colorbar_raster, xmin = cb_xmin, xmax = cb_xmax,
                    ymin = cb_ymin, ymax = cb_ymax, interpolate = TRUE) +
  annotate("rect", xmin = cb_xmin, xmax = cb_xmax, ymin = cb_ymin, ymax = cb_ymax,
           fill = NA, color = "#111111", linewidth = 0.45) +
  geom_segment(
    data = cb_ticks,
    aes(x = cb_xmax, xend = cb_xmax + 0.011, y = y, yend = y),
    color = "#111111", linewidth = 0.42
  ) +
  geom_text(
    data = cb_ticks,
    aes(x = cb_xmax + 0.018, y = y, label = val),
    hjust = 0, vjust = 0.5, size = 2.95, color = "#111111", family = "sans"
  ) +
  annotate(
    "text", x = (cb_xmin + cb_xmax) / 2, y = cb_ymax + 0.022,
    label = "Similarity\n(Jaccard index)",
    hjust = 0.5, vjust = 0, size = 3.15, lineheight = 1.05, color = "#111111", family = "sans"
  ) +

  # 6.6 竖向分隔线与右侧三栏 MP 功能注释目录
  annotate("segment", x = divider_x, xend = divider_x, y = 0.015, yend = 0.995,
           color = "#111111", linewidth = 0.42) +
  annotate(
    "text", x = 1.360, y = 0.962, label = "MP functional annotations",
    hjust = 0, vjust = 0.5, fontface = "bold", size = 3.35, color = "#111111", family = "sans"
  ) +
  geom_text(
    data = annot_plot_df,
    aes(x = x, y = y, label = text, fontface = fontface),
    hjust = 0, vjust = 0.5, size = 2.92, color = "#111111", family = "sans"
  ) +

  coord_fixed(ratio = 1, xlim = c(-0.068, 2.38), ylim = c(-0.145, 1.02), expand = FALSE, clip = "off") +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(t = 6, r = 8, b = 6, l = 6)
  )

fig_width  <- 11.8
fig_height <- 5.2

agg_png(png_path, width = fig_width, height = fig_height, units = "in", res = 300, background = "white")
print(final_plot)
invisible(dev.off())

cairo_pdf(pdf_path, width = fig_width, height = fig_height, bg = "white")
print(final_plot)
invisible(dev.off())

cat("Rendered:", png_path, "\n")
cat("Rendered:", pdf_path, "\n")
