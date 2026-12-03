# 模块：enrichment-rose
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "enrichment-rose")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 1. 环境设置与路径定位 -------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0L) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE))
} else {
  file.path(getwd(), "code")
}
root <- dirname(script_dir)
data_file <- file.path(root, "data", "enrichment_rose.csv")

# 2. 读取富集数据并构建三玫瑰极坐标几何 ---------------------------------------
enrichment <- read.csv(data_file, stringsAsFactors = FALSE)
stopifnot(
  nrow(enrichment) > 0L,
  all(c("cell_type", "treatment", "pathway", "neg_log10_padj", "highlight", "sector_rank") %in% names(enrichment))
)

cell_types <- c("AH-like", "Hepatic stellate cell-like", "Ductal cell-like")
treatments <- c("OA", "TGF-β1", "PA")

# 参考图色板：OA 桃橘、PA 深青、TGF-β1 珊瑚红；文字采用加深同色系保证可读性
fill_palette <- c("OA" = "#F8CE9A", "PA" = "#2E7E7E", "TGF-β1" = "#E75B60")
text_palette <- c("OA" = "#9E7216", "PA" = "#1E6B5C", "TGF-β1" = "#C44A4F")

# 极坐标映射参数（与左下角标尺圆环保持 1:1 完全一致的数据尺度）
r_inner <- 0.30          # 黑色圆心半径
r_scale <- 0.72          # 1 个 -log10(p-adj.) 对应的数据坐标半径增量
cell_centers <- c("AH-like" = 0, "Hepatic stellate cell-like" = 17.5, "Ductal cell-like" = 35.0)
center_y <- 0.9

# 每个处理扇区的顺时针角度范围（0 度为正上方 12 点钟方向）
sector_angles <- list(
  "OA"     = c(260, 360),
  "TGF-β1" = c(0, 128),
  "PA"     = c(128, 260)
)

make_wedge_poly <- function(cx, cy, r0, r1, deg_start, deg_end, poly_id, treatment, n_arc = 16L) {
  a_out <- seq(deg_start, deg_end, length.out = n_arc) * pi / 180
  a_in <- rev(a_out)
  data.frame(
    x = c(cx + r1 * sin(a_out), cx + r0 * sin(a_in)),
    y = c(cy + r1 * cos(a_out), cy + r0 * cos(a_in)),
    poly_id = poly_id,
    treatment = treatment,
    stringsAsFactors = FALSE
  )
}

make_circle_path <- function(cx, cy, radius, path_id, n_pts = 120L) {
  ang <- seq(0, 2 * pi, length.out = n_pts)
  data.frame(
    x = cx + radius * cos(ang),
    y = cy + radius * sin(ang),
    path_id = path_id,
    stringsAsFactors = FALSE
  )
}

# 按单行/双行标签高度动态分配纵坐标，避免换行标签与邻行拥挤
allocate_y_slots <- function(labels, y_top, y_bottom) {
  n_lines <- vapply(strsplit(labels, "\n", fixed = TRUE), length, integer(1))
  weights <- ifelse(n_lines > 1L, 1.48, 1.0)
  gaps <- 0.5 * (weights[-length(weights)] + weights[-1])
  cum_pos <- c(0, cumsum(gaps))
  y_top - (cum_pos / max(cum_pos)) * (y_top - y_bottom)
}

wedge_list <- list()
ring_list <- list()
core_list <- list()
leader_list <- list()
label_list <- list()
poly_counter <- 0L
line_counter <- 0L

for (ct in cell_types) {
  cx <- cell_centers[[ct]]
  cy <- center_y
  sub_ct <- enrichment[enrichment$cell_type == ct, , drop = FALSE]

  # 中心暗核与 0.5 / 1.0 白色阈值圆环
  core_list[[length(core_list) + 1L]] <- make_circle_path(cx, cy, r_inner, paste0("core_", ct))
  ring_list[[length(ring_list) + 1L]] <- make_circle_path(cx, cy, r_inner + 0.5 * r_scale, paste0("r05_", ct))
  ring_list[[length(ring_list) + 1L]] <- make_circle_path(cx, cy, r_inner + 1.0 * r_scale, paste0("r10_", ct))

  # 先计算该玫瑰最长 TGF-β1 柱底端 y，确保 PA 顶部标签位于红柱下方且无重叠
  sub_tgf <- sub_ct[sub_ct$treatment == "TGF-β1", , drop = FALSE]
  max_tgf_r <- r_inner + max(sub_tgf$neg_log10_padj) * r_scale
  tgf_bottom_y <- cy + max_tgf_r * cos(128 * pi / 180)

  for (tr in treatments) {
    sub_tr <- sub_ct[sub_ct$treatment == tr, , drop = FALSE]
    sub_tr <- sub_tr[order(sub_tr$sector_rank), , drop = FALSE]
    n_bars <- nrow(sub_tr)
    ang_rng <- sector_angles[[tr]]
    edges <- seq(ang_rng[1], ang_rng[2], length.out = n_bars + 1L)
    mids <- 0.5 * (edges[-1] + edges[-length(edges)])
    r_tips <- r_inner + sub_tr$neg_log10_padj * r_scale

    # 扇形柱多边形
    for (i in seq_len(n_bars)) {
      poly_counter <- poly_counter + 1L
      wedge_list[[poly_counter]] <- make_wedge_poly(
        cx, cy, r_inner, r_tips[i], edges[i], edges[i + 1L],
        poly_id = poly_counter, treatment = tr
      )
    }

    tip_x <- cx + r_tips * sin(mids * pi / 180)
    tip_y <- cy + r_tips * cos(mids * pi / 180)

    if (tr == "OA") {
      # OA 在左上方：按从上到下（12 点逆时针至 9 点）排序，文字左列右对齐，底端留白避开下方 PA 柱
      idx_ord <- rev(seq_len(n_bars))
      ordered_labels <- sub_tr$pathway[idx_ord]
      y_slots <- allocate_y_slots(ordered_labels, y_top = cy + 5.75, y_bottom = cy + 0.18)
      x_text <- cx - 2.95
      for (k in seq_along(idx_ord)) {
        i <- idx_ord[k]
        line_counter <- line_counter + 1L
        x_elbow <- min(tip_x[i] - 0.16, x_text + 0.52)
        leader_list[[line_counter]] <- data.frame(
          x = c(tip_x[i], x_elbow, x_text + 0.08),
          y = c(tip_y[i], y_slots[k], y_slots[k]),
          line_id = line_counter,
          stringsAsFactors = FALSE
        )
        label_list[[length(label_list) + 1L]] <- data.frame(
          x = x_text,
          y = y_slots[k],
          label = sub_tr$pathway[i],
          treatment = tr,
          hjust = 1,
          fontface = if (sub_tr$highlight[i]) "bold.italic" else "italic",
          stringsAsFactors = FALSE
        )
      }
    } else if (tr == "TGF-β1") {
      # TGF-β1 在右侧：顺时针由上到下，垂直向上 + 水平向右 L 型折线（零交叉）
      y_slots <- allocate_y_slots(sub_tr$pathway, y_top = cy + 5.65, y_bottom = cy - 0.35)
      x_text_vec <- pmax(cx + 1.45, tip_x + 0.42)
      x_text_vec <- cummax(x_text_vec)
      for (k in seq_len(n_bars)) {
        line_counter <- line_counter + 1L
        leader_list[[line_counter]] <- data.frame(
          x = c(tip_x[k], tip_x[k], x_text_vec[k] - 0.08),
          y = c(tip_y[k], y_slots[k], y_slots[k]),
          line_id = line_counter,
          stringsAsFactors = FALSE
        )
        label_list[[length(label_list) + 1L]] <- data.frame(
          x = x_text_vec[k],
          y = y_slots[k],
          label = sub_tr$pathway[k],
          treatment = tr,
          hjust = 0,
          fontface = if (sub_tr$highlight[k]) "bold.italic" else "italic",
          stringsAsFactors = FALSE
        )
      }
    } else if (tr == "PA") {
      # PA 在底部：起始高度严格低于最长 TGF-β1 红柱底端，避免任何文字压住柱尖
      pa_top <- min(cy - 3.65, tgf_bottom_y - 0.65)
      pa_bot <- pa_top - 5.15
      y_slots <- allocate_y_slots(sub_tr$pathway, y_top = pa_top, y_bottom = pa_bot)
      x_text_vec <- pmax(tip_x + 0.50, seq(cx + 1.35, cx - 1.45, length.out = n_bars))
      for (k in seq_len(n_bars)) {
        line_counter <- line_counter + 1L
        y_elbow <- min(y_slots[k], tip_y[k] - 0.25)
        leader_list[[line_counter]] <- data.frame(
          x = c(tip_x[k], tip_x[k], x_text_vec[k] - 0.08),
          y = c(tip_y[k], y_elbow, y_elbow),
          line_id = line_counter,
          stringsAsFactors = FALSE
        )
        label_list[[length(label_list) + 1L]] <- data.frame(
          x = x_text_vec[k],
          y = y_elbow,
          label = sub_tr$pathway[k],
          treatment = tr,
          hjust = 0,
          fontface = if (sub_tr$highlight[k]) "bold.italic" else "italic",
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

wedges_df <- do.call(rbind, wedge_list)
rings_df <- do.call(rbind, ring_list)
cores_df <- do.call(rbind, core_list)
leaders_df <- do.call(rbind, leader_list)
labels_df <- do.call(rbind, label_list)

titles_df <- data.frame(
  x = unname(cell_centers),
  y = center_y + 7.10,
  label = names(cell_centers),
  stringsAsFactors = FALSE
)

# 3. 构造左下角 1:1 同比例圆环标尺与处理条件图例 -----------------------------
leg_cx <- -8.30
leg_cy <- -6.45
leg_r05 <- r_inner + 0.5 * r_scale
leg_r10 <- r_inner + 1.0 * r_scale

leg_rings <- rbind(
  make_circle_path(leg_cx, leg_cy, leg_r05, "leg_r05"),
  make_circle_path(leg_cx, leg_cy, leg_r10, "leg_r10")
)

leg_ticks <- data.frame(
  x = c(leg_cx, leg_cx),
  xend = c(leg_cx + leg_r10 + 0.55, leg_cx + leg_r10 + 0.55),
  y = c(leg_cy + leg_r05, leg_cy - leg_r10),
  yend = c(leg_cy + leg_r05, leg_cy - leg_r10)
)

leg_tick_labels <- data.frame(
  x = c(leg_cx + leg_r10 + 0.68, leg_cx + leg_r10 + 0.68),
  y = c(leg_cy + leg_r05, leg_cy - leg_r10),
  label = c("0.5", "1")
)

# 处理色块图例位于最底层 PA 引导线下方，完全避免交叉
swatch_df <- data.frame(
  xmin = c(-9.45, -7.65, -5.95),
  xmax = c(-8.90, -7.10, -5.40),
  ymin = rep(-9.35, 3),
  ymax = rep(-8.80, 3),
  treatment = c("OA", "PA", "TGF-β1"),
  label_x = c(-8.72, -6.92, -5.22),
  label_y = rep(-9.07, 3),
  stringsAsFactors = FALSE
)

# 4. 组装单画布极坐标富集玫瑰图 -----------------------------------------------
figure <- ggplot() +
  geom_path(
    data = leaders_df,
    aes(x = x, y = y, group = line_id),
    colour = "#4D4D4D",
    linewidth = 0.34,
    lineend = "round",
    linejoin = "round"
  ) +
  geom_polygon(
    data = wedges_df,
    aes(x = x, y = y, group = poly_id, fill = treatment),
    colour = "#242424",
    linewidth = 0.28
  ) +
  geom_polygon(
    data = cores_df,
    aes(x = x, y = y, group = path_id),
    fill = "#181818",
    colour = "#E0E0E0",
    linewidth = 0.22
  ) +
  geom_path(
    data = rings_df,
    aes(x = x, y = y, group = path_id),
    colour = "#FFFFFF",
    linewidth = 0.34,
    alpha = 0.88
  ) +
  geom_text(
    data = labels_df,
    aes(x = x, y = y, label = label, colour = treatment, hjust = hjust, fontface = fontface),
    size = 2.65,
    lineheight = 0.88
  ) +
  geom_text(
    data = titles_df,
    aes(x = x, y = y, label = label),
    size = 4.6,
    fontface = "plain",
    colour = "#1A1A1A"
  ) +
  annotate(
    "text",
    x = -9.15,
    y = center_y + 7.20,
    label = "F",
    size = 6.2,
    fontface = "bold",
    colour = "black",
    hjust = 0
  ) +
  annotate(
    "text",
    x = leg_cx + 0.50,
    y = leg_cy + leg_r10 + 0.68,
    label = "-log[10]*'(p-adj.)'",
    parse = TRUE,
    size = 3.55,
    colour = "#1A1A1A",
    hjust = 0.5
  ) +
  geom_path(
    data = leg_rings,
    aes(x = x, y = y, group = path_id),
    colour = "#404040",
    linewidth = 0.40
  ) +
  geom_segment(
    data = leg_ticks,
    aes(x = x, xend = xend, y = y, yend = yend),
    colour = "#404040",
    linewidth = 0.38
  ) +
  geom_text(
    data = leg_tick_labels,
    aes(x = x, y = y, label = label),
    size = 3.25,
    colour = "#1A1A1A",
    hjust = 0
  ) +
  geom_rect(
    data = swatch_df,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = treatment),
    colour = "#242424",
    linewidth = 0.35
  ) +
  geom_text(
    data = swatch_df,
    aes(x = label_x, y = label_y, label = treatment),
    size = 3.55,
    colour = "#1A1A1A",
    hjust = 0
  ) +
  scale_fill_manual(values = fill_palette) +
  scale_colour_manual(values = text_palette) +
  coord_fixed(ratio = 1, xlim = c(-9.9, 43.2), ylim = c(-9.7, 8.6), clip = "off") +
  theme_void() +
  theme(
    legend.position = "none",
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(t = 6, r = 6, b = 6, l = 6)
  )

# 5. 导出高分辨率预览图与矢量 PDF ---------------------------------------------
ggsave(
  filename = file.path(output_root, "preview.png"),
  plot = figure,
  device = ragg::agg_png,
  width = 14.8,
  height = 5.3,
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(output_root, "figure.pdf"),
  plot = figure,
  device = grDevices::cairo_pdf,
  width = 14.8,
  height = 5.3,
  bg = "white"
)
