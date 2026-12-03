# 模块：communication-chord
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "communication-chord")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 1. 环境加载与路径解析 -------------------------------------------------------
resolve_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

script_dir  <- resolve_script_dir()
root <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = FALSE)
data_dir    <- file.path(root, "data")

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ragg)
})

# 2. 读取合成示例数据 ---------------------------------------------------------
focal_meta     <- read_csv(file.path(data_dir, "focal_cells.csv"), show_col_types = FALSE)
treatment_meta <- read_csv(file.path(data_dir, "treatments.csv"), show_col_types = FALSE)
chord_links    <- read_csv(file.path(data_dir, "chord_links.csv"), show_col_types = FALSE)

# 3. 几何参数与面板网格坐标定义 -----------------------------------------------
# 3个处理块(OA, PA, TGF-β1) × 2行(Enforced, Reduced) × 5列(AH..SMCs)
R_out      <- 0.90
R_in       <- 0.72
R_partner  <- 0.89
R_label    <- 1.03

col_pitch  <- 3.70
col_x      <- (seq_len(nrow(focal_meta)) - 1) * col_pitch

# 每个处理块内部：Enforced 标签向下、Reduced 标签向上，中间留足呼吸空间
block_height <- 5.55
block_tops   <- c(0, -block_height, -2 * block_height)
enforced_dy  <- 1.24
reduced_dy   <- 4.31

panel_grid <- expand.grid(
  col_index   = focal_meta$col_index,
  direction   = c("Enforced", "Reduced"),
  block_index = treatment_meta$block_index,
  stringsAsFactors = FALSE
) |>
  as_tibble() |>
  left_join(focal_meta, by = "col_index") |>
  left_join(treatment_meta, by = "block_index") |>
  mutate(
    cx = col_x[col_index],
    cy = ifelse(
      direction == "Enforced",
      block_tops[block_index] - enforced_dy,
      block_tops[block_index] - reduced_dy
    )
  )

# 4. 构造半圆弧与三次贝塞尔弦带多边形辅助函数 ---------------------------------
make_arc_band <- function(cx, cy, a1, a2, r_in, r_out, n = 60L) {
  ang <- seq(a1, a2, length.out = n)
  tibble(
    x = c(cx + r_out * cos(ang), cx + r_in * cos(rev(ang))),
    y = c(cy + r_out * sin(ang), cy + r_in * sin(rev(ang)))
  )
}

make_arc_line <- function(cx, cy, a1, a2, r, n = 60L) {
  ang <- seq(a1, a2, length.out = n)
  tibble(
    x = cx + r * cos(ang),
    y = cy + r * sin(ang)
  )
}

cubic_bezier <- function(p0, c1, c2, p1, n = 28L) {
  t <- seq(0, 1, length.out = n)
  u <- 1 - t
  cbind(
    x = u^3 * p0[1] + 3 * u^2 * t * c1[1] + 3 * u * t^2 * c2[1] + t^3 * p1[1],
    y = u^3 * p0[2] + 3 * u^2 * t * c1[2] + 3 * u * t^2 * c2[2] + t^3 * p1[2]
  )
}

make_chord_ribbon <- function(cx, cy, a1, a2, b1, b2, r_a, r_b, pull = 0.22, n = 26L) {
  # 从焦细胞弧段 [a1, a2] 平滑连接至配对细胞弧段 [b1, b2]
  arc_a <- seq(a1, a2, length.out = 8L)
  arc_b <- seq(b1, b2, length.out = 8L)

  pa1 <- c(cx + r_a * cos(a1), cy + r_a * sin(a1))
  pa2 <- c(cx + r_a * cos(a2), cy + r_a * sin(a2))
  pb1 <- c(cx + r_b * cos(b1), cy + r_b * sin(b1))
  pb2 <- c(cx + r_b * cos(b2), cy + r_b * sin(b2))

  ca2 <- c(cx + r_a * pull * cos(a2), cy + r_a * pull * sin(a2))
  cb1 <- c(cx + r_b * pull * cos(b1), cy + r_b * pull * sin(b1))
  cb2 <- c(cx + r_b * pull * cos(b2), cy + r_b * pull * sin(b2))
  ca1 <- c(cx + r_a * pull * cos(a1), cy + r_a * pull * sin(a1))

  edge_1 <- cubic_bezier(pa2, ca2, cb1, pb1, n = n)
  edge_2 <- cubic_bezier(pb2, cb2, ca1, pa1, n = n)

  tibble(
    x = c(cx + r_a * cos(arc_a), edge_1[, 1], cx + r_b * cos(arc_b), edge_2[, 1]),
    y = c(cy + r_a * sin(arc_a), edge_1[, 2], cy + r_b * sin(arc_b), edge_2[, 2])
  )
}

# 5. 生成全部 30 个微弦图的几何图层数据 ---------------------------------------
focal_arc_list   <- list()
partner_arc_list <- list()
baseline_list    <- list()
ribbon_list      <- list()
label_list       <- list()

poly_id_counter <- 1L
line_id_counter <- 1L

for (idx in seq_len(nrow(panel_grid))) {
  pg <- panel_grid[idx, ]
  sub_links <- chord_links |>
    filter(
      treatment  == pg$treatment,
      direction  == pg$direction,
      focal_cell == pg$focal_cell
    ) |>
    arrange(partner_ord, chord_id)

  is_enforced <- pg$direction == "Enforced"

  # 焦细胞粗弧段与配对侧细灰弧段角度范围
  if (is_enforced) {
    f_start <- 0.02
    f_end   <- pi - 0.02
    p_start <- pi + 0.04
    p_end   <- 2 * pi - 0.04
  } else {
    f_start <- pi + 0.02
    f_end   <- 2 * pi - 0.02
    p_start <- pi - 0.04
    p_end   <- 0.04
  }

  # 外圈焦细胞厚弧
  fa <- make_arc_band(pg$cx, pg$cy, f_start, f_end, R_in, R_out, n = 64L)
  fa$group_id <- poly_id_counter
  fa$fill_hex <- pg$focal_hex
  focal_arc_list[[length(focal_arc_list) + 1L]] <- fa
  poly_id_counter <- poly_id_counter + 1L

  # 对侧配对细胞细灰弧
  pa <- make_arc_line(pg$cx, pg$cy, p_start, p_end, R_partner, n = 64L)
  pa$group_id <- line_id_counter
  partner_arc_list[[length(partner_arc_list) + 1L]] <- pa
  line_id_counter <- line_id_counter + 1L

  # 极简空态/单配对基线（如 OA-Enforced-SMCs 与 TGF-β1-Reduced-SMCs）
  if (all(sub_links$signal_flow == "none")) {
    baseline_list[[length(baseline_list) + 1L]] <- tibble(
      x = pg$cx - R_out, xend = pg$cx + R_out,
      y = pg$cy,         yend = pg$cy
    )
    lab_ang <- if (is_enforced) -pi / 6 else pi / 6
    label_list[[length(label_list) + 1L]] <- tibble(
      x      = pg$cx + (R_label + 0.04) * cos(lab_ang),
      y      = pg$cy + (R_label + 0.04) * sin(lab_ang),
      label  = sub_links$partner_cell[1L],
      angle  = 0,
      hjust  = 0
    )
    next
  }

  # 按配对细胞顺序分配对侧半圆的扇区角度
  partners_df <- sub_links |>
    group_by(partner_ord, partner_cell) |>
    summarise(p_weight = sum(weight), .groups = "drop") |>
    arrange(partner_ord)

  n_p <- nrow(partners_df)
  total_p_span <- abs(p_end - p_start)
  p_dir <- sign(p_end - p_start)
  gap_rad <- min(0.075, total_p_span * 0.16 / max(n_p, 1L))
  avail_p_span <- total_p_span - gap_rad * (n_p + 1L)

  # 为避免单个标签过窄，将扇区权重做温和压缩后分配角度
  p_alloc <- (partners_df$p_weight^0.75)
  p_alloc <- p_alloc / sum(p_alloc) * avail_p_span

  cur_ang <- p_start + p_dir * gap_rad
  partners_df$ang_start <- numeric(n_p)
  partners_df$ang_end   <- numeric(n_p)
  partners_df$ang_mid   <- numeric(n_p)

  for (j in seq_len(n_p)) {
    partners_df$ang_start[j] <- cur_ang
    partners_df$ang_end[j]   <- cur_ang + p_dir * p_alloc[j]
    partners_df$ang_mid[j]   <- (partners_df$ang_start[j] + partners_df$ang_end[j]) / 2
    cur_ang <- partners_df$ang_end[j] + p_dir * gap_rad
  }

  # 构造辐射状配对标签（左半圆自动旋转180°保持正向可读）
  for (j in seq_len(n_p)) {
    th <- partners_df$ang_mid[j]
    deg <- (th * 180 / pi) %% 360
    if (deg > 90 && deg < 270) {
      rot <- deg - 180
      hj  <- 1
    } else {
      rot <- deg
      hj  <- 0
    }
    label_list[[length(label_list) + 1L]] <- tibble(
      x     = pg$cx + R_label * cos(th),
      y     = pg$cy + R_label * sin(th),
      label = partners_df$partner_cell[j],
      angle = rot,
      hjust = hj
    )
  }

  # 在焦细胞半圆与配对细胞扇区内部分配每条弦带的起止角度
  # 将焦细胞侧按流向与交叉顺序排布，呈现自然交织的弦束
  f_span <- abs(f_end - f_start) * 0.90
  f_pad  <- (abs(f_end - f_start) - f_span) / 2
  f_base <- f_start + f_pad

  sub_links <- sub_links |>
    mutate(
      # 轻微交错顺序以还原自然弦交叉
      focal_order = order(
        ifelse(signal_flow == "incoming", 1, 2),
        (partner_ord * 3 + chord_id) %% max(n_p, 1L),
        -weight
      )
    )

  # 计算焦细胞侧每条弦带的弧宽（按真实权重比例缩放并限制单条过宽，稀疏面板保持纤细留白）
  n_links     <- nrow(sub_links)
  total_w     <- sum(sub_links$weight)
  fill_ratio  <- min(0.84, max(0.16, total_w / 14.5))
  f_gap       <- min(0.020, f_span * 0.25 / max(n_links, 1L))
  f_avail     <- max(f_span - f_gap * max(n_links - 1L, 0L), f_span * 0.40)
  f_widths    <- pmin((sub_links$weight / total_w) * f_avail * fill_ratio, 0.16)

  # 将弦带居中排布在焦细胞弧段上
  used_f_span <- sum(f_widths) + f_gap * max(n_links - 1L, 0L)
  ord_idx <- order(sub_links$focal_order)
  f_a1 <- numeric(n_links)
  f_a2 <- numeric(n_links)
  cur_f <- f_base + (f_span - used_f_span) / 2
  for (k in ord_idx) {
    f_a1[k] <- cur_f
    f_a2[k] <- cur_f + f_widths[k]
    cur_f   <- f_a2[k] + f_gap
  }
  sub_links$f_a1 <- f_a1
  sub_links$f_a2 <- f_a2

  # 计算配对侧每个扇区内部各弦带的弧宽（与焦细胞侧协调，避免稀疏面板过度拉宽）
  sub_links$p_b1 <- numeric(n_links)
  sub_links$p_b2 <- numeric(n_links)

  for (j in seq_len(n_p)) {
    p_name <- partners_df$partner_cell[j]
    idx_p  <- which(sub_links$partner_cell == p_name)
    s_a    <- partners_df$ang_start[j]
    e_a    <- partners_df$ang_end[j]
    span_j <- abs(e_a - s_a)
    dir_j  <- sign(e_a - s_a)
    w_j    <- sub_links$weight[idx_p]
    p_fill <- min(0.76, max(0.14, sum(w_j) / 3.2))
    w_frac <- pmin((w_j / sum(w_j)) * span_j * p_fill, 0.14)
    g_j    <- (span_j - sum(w_frac)) / (length(idx_p) + 1L)

    cur_p <- s_a + dir_j * g_j
    for (m in seq_along(idx_p)) {
      ii <- idx_p[m]
      sub_links$p_b1[ii] <- cur_p
      sub_links$p_b2[ii] <- cur_p + dir_j * w_frac[m]
      cur_p <- sub_links$p_b2[ii] + dir_j * g_j
    }
  }

  # 先绘制灰色 incoming 弦，再叠加彩色 outgoing 弦（弦端略伸入厚弧内缘实现无缝衔接）
  draw_order <- order(ifelse(sub_links$signal_flow == "incoming", 1, 2), sub_links$weight)
  for (k in draw_order) {
    lk <- sub_links[k, ]
    rb <- make_chord_ribbon(
      cx = pg$cx, cy = pg$cy,
      a1 = lk$f_a1, a2 = lk$f_a2,
      b1 = lk$p_b1, b2 = lk$p_b2,
      r_a = R_in + 0.015,
      r_b = R_partner,
      pull = 0.24,
      n = 24L
    )
    rb$group_id   <- poly_id_counter
    rb$fill_hex   <- if (lk$signal_flow == "outgoing") pg$focal_hex else "#C4C4C4"
    rb$alpha_val  <- if (lk$signal_flow == "outgoing") 0.88 else 0.78
    rb$layer_rank <- if (lk$signal_flow == "outgoing") 2L else 1L
    ribbon_list[[length(ribbon_list) + 1L]] <- rb
    poly_id_counter <- poly_id_counter + 1L
  }
}

focal_arcs_df   <- bind_rows(focal_arc_list)
partner_arcs_df <- bind_rows(partner_arc_list)
baselines_df    <- bind_rows(baseline_list)
ribbons_df      <- bind_rows(ribbon_list)
labels_df       <- bind_rows(label_list)

# 6. 构造外框分隔线、列标题与左侧处理/方向标注 --------------------------------
box_xmin <- min(col_x) - 1.92
box_xmax <- max(col_x) + 1.92

block_boxes <- tibble(
  block_index = treatment_meta$block_index,
  xmin = box_xmin,
  xmax = box_xmax,
  ymax = block_tops,
  ymin = block_tops - block_height
)

col_headers <- focal_meta |>
  mutate(
    x = col_x[col_index],
    y = block_tops[1] + 0.58
  )

treat_labels <- treatment_meta |>
  mutate(
    x = box_xmin - 2.60,
    y = block_tops[block_index] - block_height / 2
  )

dir_labels <- expand.grid(
  block_index = treatment_meta$block_index,
  direction   = c("Enforced", "Reduced"),
  stringsAsFactors = FALSE
) |>
  as_tibble() |>
  mutate(
    x = box_xmin - 0.32,
    y = ifelse(
      direction == "Enforced",
      block_tops[block_index] - enforced_dy,
      block_tops[block_index] - reduced_dy
    )
  )

# 7. 组装完整 ggplot2 图形对象 ------------------------------------------------
p_chord <- ggplot() +
  # 三个处理块的外框（灰细线，无缝拼接）
  geom_rect(
    data = block_boxes,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "white", color = "#A8A8A8", linewidth = 0.55
  ) +
  # 先绘灰色传入弦，再绘焦细胞彩色传出弦
  geom_polygon(
    data = filter(ribbons_df, layer_rank == 1L),
    aes(x = x, y = y, group = group_id, fill = fill_hex),
    alpha = 0.78, color = NA
  ) +
  geom_polygon(
    data = filter(ribbons_df, layer_rank == 2L),
    aes(x = x, y = y, group = group_id, fill = fill_hex),
    alpha = 0.90, color = NA
  ) +
  # 极简单配对水平基线
  geom_segment(
    data = baselines_df,
    aes(x = x, xend = xend, y = y, yend = yend),
    color = "#8C8C8C", linewidth = 0.45
  ) +
  # 配对侧细灰半圆环
  geom_path(
    data = partner_arcs_df,
    aes(x = x, y = y, group = group_id),
    color = "#C6C6C6", linewidth = 0.45
  ) +
  # 焦细胞外圈厚彩色半圆弧
  geom_polygon(
    data = focal_arcs_df,
    aes(x = x, y = y, group = group_id, fill = fill_hex),
    color = NA
  ) +
  # 辐射状配对细胞名称
  geom_text(
    data = labels_df,
    aes(x = x, y = y, label = label, angle = angle, hjust = hjust),
    vjust = 0.5, size = 2.45, color = "#1A1A1A", family = "sans"
  ) +
  # 顶部焦细胞列标题
  geom_text(
    data = col_headers,
    aes(x = x, y = y, label = focal_cell),
    size = 4.2, color = "#1A1A1A", family = "sans", vjust = 0
  ) +
  # 左侧加粗彩色处理条件标签
  geom_text(
    data = treat_labels,
    aes(x = x, y = y, label = treatment, color = treat_hex),
    size = 4.2, fontface = "bold", hjust = 0, family = "sans"
  ) +
  # 左侧斜体 Enforced / Reduced 行标签
  geom_text(
    data = dir_labels,
    aes(x = x, y = y, label = direction),
    size = 3.9, fontface = "italic", hjust = 1, color = "#1A1A1A", family = "sans"
  ) +
  scale_fill_identity() +
  scale_color_identity() +
  coord_equal(
    xlim = c(box_xmin - 2.75, box_xmax + 0.25),
    ylim = c(min(block_boxes$ymin) - 0.30, max(block_boxes$ymax) + 1.15),
    expand = FALSE,
    clip = "off"
  ) +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = margin(8, 10, 8, 8)
  )

# 8. 导出高分辨率 PNG 与矢量 PDF ----------------------------------------------
# 严格贴合 coord_equal 的数据宽高比，避免多余白边
x_span <- (box_xmax + 0.25) - (box_xmin - 2.75)
y_span <- (max(block_boxes$ymax) + 1.15) - (min(block_boxes$ymin) - 0.30)
fig_width  <- 10.6
fig_height <- round(fig_width * (y_span / x_span), 2)

ragg::agg_png(
  filename = file.path(output_root, "preview.png"),
  width = fig_width, height = fig_height, units = "in", res = 300,
  background = "white"
)
print(p_chord)
invisible(dev.off())

grDevices::cairo_pdf(
  filename = file.path(output_root, "figure.pdf"),
  width = fig_width, height = fig_height, bg = "white"
)
print(p_chord)
invisible(dev.off())

message("Rendered 05-communication-chord successfully.")
