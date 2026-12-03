# 模块：communication-shell
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "communication-shell")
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
  library(patchwork)
  library(ragg)
})

# 2. 读取合成示例数据 ---------------------------------------------------------
nodes_df    <- read_csv(file.path(data_dir, "nodes.csv"), show_col_types = FALSE)
panels_meta <- read_csv(file.path(data_dir, "panels.csv"), show_col_types = FALSE)
edges_df    <- read_csv(file.path(data_dir, "edges.csv"), show_col_types = FALSE)

# 3. 计算圆周节点与标签坐标 ---------------------------------------------------
R_circle <- 1.00

nodes_coord <- nodes_df |>
  mutate(
    rad = angle_deg * pi / 180,
    x   = R_circle * cos(rad),
    y   = R_circle * sin(rad),
    # 将标签置于节点外侧，兼顾上下左右避免遮挡扇形边
    lab_r = case_when(
      cell_type %in% c("Epi", "CD8+T", "Mac") ~ 1.19,
      cell_type %in% c("CD4+T", "Plasma", "DC", "BC") ~ 1.17,
      TRUE ~ 1.15
    ),
    lx    = lab_r * cos(rad),
    ly    = lab_r * sin(rad),
    hjust = case_when(
      cos(rad) >  0.30 ~ 0,
      cos(rad) < -0.30 ~ 1,
      TRUE ~ 0.5
    ),
    vjust = case_when(
      sin(rad) >  0.75 ~ 0,
      sin(rad) < -0.75 ~ 1,
      TRUE ~ 0.5
    )
  )

# 4. 二次贝塞尔曲线与自分泌环几何生成函数 -------------------------------------
quad_bezier_pts <- function(x0, y0, cx, cy, x1, y1, n = 48L) {
  t <- seq(0, 1, length.out = n)
  u <- 1 - t
  tibble(
    t = t,
    x = u^2 * x0 + 2 * u * t * cx + t^2 * x1,
    y = u^2 * y0 + 2 * u * t * cy + t^2 * y1
  )
}

self_loop_pts <- function(x0, y0, rad, loop_len = 0.34, spread = 0.42, n = 60L) {
  # 沿节点径向朝外绘制闭合水滴形三次贝塞尔自分泌环
  a1 <- rad - spread
  a2 <- rad + spread
  c1 <- c(x0 + loop_len * cos(a1), y0 + loop_len * sin(a1))
  c2 <- c(x0 + loop_len * cos(a2), y0 + loop_len * sin(a2))
  t  <- seq(0, 1, length.out = n)
  u  <- 1 - t
  tibble(
    t = t,
    x = u^3 * x0 + 3 * u^2 * t * c1[1] + 3 * u * t^2 * c2[1] + t^3 * x0,
    y = u^3 * y0 + 3 * u^2 * t * c1[2] + 3 * u * t^2 * c2[2] + t^3 * y0
  )
}

format_weight <- function(val) {
  ifelse(val < 0.08, "0.05", ifelse(abs(val - round(val)) < 1e-6, sprintf("%.0f", val), sprintf("%.1f", val)))
}

# 5. 单面板贝壳图构建函数 -----------------------------------------------------
# 与原论文一致：C 组(Epi: NT/PT) 与 F 组(Fib: PT/MT) 各自使用组内最大权重标度
pair_max_w <- edges_df |>
  group_by(sender) |>
  summarise(max_w = max(strength, na.rm = TRUE), .groups = "drop")

build_shell_panel <- function(pid) {
  p_info <- filter(panels_meta, panel_id == pid)
  s_name <- p_info$sender[1L]
  s_node <- filter(nodes_coord, cell_type == s_name)
  s_col  <- s_node$node_hex[1L]
  ref_max_w <- pair_max_w$max_w[pair_max_w$sender == s_name][1L]
  lw_max <- if (s_name == "Epi") 4.8 else 6.4

  p_edges <- edges_df |>
    filter(panel_id == pid) |>
    left_join(select(nodes_coord, cell_type, x0 = x, y0 = y, rad0 = rad), by = c("sender" = "cell_type")) |>
    left_join(select(nodes_coord, cell_type, x1 = x, y1 = y, rad1 = rad), by = c("target" = "cell_type"))

  # 按同源比较组统一缩放线宽（毫米单位，宽厚饱满的半透明扇面）
  curve_list <- list()
  elabel_list <- list()

  for (i in seq_len(nrow(p_edges))) {
    e <- p_edges[i, ]
    lw <- 0.55 + (e$strength / ref_max_w) * lw_max

    if (e$sender == e$target) {
      # 自分泌环
      l_len <- if (e$strength < 0.1) 0.30 else 0.40
      pts <- self_loop_pts(e$x0, e$y0, e$rad0, loop_len = l_len, spread = 0.44, n = 64L)
      pts$edge_id <- i
      pts$lw      <- if (e$strength < 0.1) 0.65 else lw * 0.78
      pts$e_alpha <- if (e$strength < 0.1) 0.58 else 0.54
      curve_list[[length(curve_list) + 1L]] <- pts

      apex <- pts[round(nrow(pts) / 2), ]
      elabel_list[[length(elabel_list) + 1L]] <- tibble(
        x     = apex$x + 0.09 * cos(e$rad0),
        y     = apex$y + 0.09 * sin(e$rad0),
        label = format_weight(e$strength)
      )
    } else {
      # 跨亚群弧线：一致采用左侧法向量弯曲（模拟 igraph edge.curved = 0.18）
      dx <- e$x1 - e$x0
      dy <- e$y1 - e$y0
      curv <- 0.18
      mx <- (e$x0 + e$x1) / 2 + curv * (-dy)
      my <- (e$y0 + e$y1) / 2 + curv * ( dx)

      pts <- quad_bezier_pts(e$x0, e$y0, mx, my, e$x1, e$y1, n = 48L)
      pts$edge_id <- i
      pts$lw      <- lw
      pts$e_alpha <- 0.52
      curve_list[[length(curve_list) + 1L]] <- pts

      # 根据目标方位微调标签在弧线上的位置参数 t，彻底避免相邻数字碰撞
      t_pos <- case_when(
        s_name == "Epi" & e$target == "CD4+T"  ~ 0.56,
        s_name == "Epi" & e$target == "CD8+T"  ~ 0.52,
        s_name == "Epi" & e$target == "NK"     ~ 0.55,
        s_name == "Epi" & e$target == "NKT"    ~ 0.45,
        s_name == "Epi" & e$target == "BC"     ~ 0.52,
        s_name == "Epi" & e$target == "Plasma" ~ 0.60,
        s_name == "Epi" & e$target == "DC"     ~ 0.62,
        s_name == "Epi" & e$target == "Mac"    ~ 0.55,
        s_name == "Fib" & e$target == "Endo"   ~ 0.54,
        s_name == "Fib" & e$target == "Mac"    ~ 0.64,
        s_name == "Fib" & e$target == "DC"     ~ 0.56,
        s_name == "Fib" & e$target == "Plasma" ~ 0.60,
        s_name == "Fib" & e$target == "BC"     ~ 0.54,
        s_name == "Fib" & e$target == "NKT"    ~ 0.50,
        s_name == "Fib" & e$target == "NK"     ~ 0.50,
        s_name == "Fib" & e$target == "CD8+T"  ~ 0.54,
        s_name == "Fib" & e$target == "CD4+T"  ~ 0.60,
        s_name == "Fib" & e$target == "Epi"    ~ 0.50,
        TRUE ~ 0.52
      )
      idx_t <- max(1L, min(nrow(pts), round(t_pos * nrow(pts))))
      elabel_list[[length(elabel_list) + 1L]] <- tibble(
        x     = pts$x[idx_t],
        y     = pts$y[idx_t],
        label = format_weight(e$strength)
      )
    }
  }

  curves_df <- bind_rows(curve_list)
  elabels_df <- bind_rows(elabel_list)

  # 若存在显著自分泌环（Fib），将发送者文字标签略微向右偏移避开环路
  panel_nodes <- nodes_coord |>
    mutate(
      lx = ifelse(cell_type == "Fib" & s_name == "Fib", x + 0.16, lx),
      ly = ifelse(cell_type == "Fib" & s_name == "Fib", y - 0.03, ly),
      hjust = ifelse(cell_type == "Fib" & s_name == "Fib", 0, hjust),
      vjust = ifelse(cell_type == "Fib" & s_name == "Fib", 0.5, vjust),
      lx = ifelse(cell_type == "Epi" & pid == "epi_pt", x + 0.19, lx),
      ly = ifelse(cell_type == "Epi" & pid == "epi_pt", y + 0.11, ly)
    )

  ggplot() +
    # 1) 半透明圆头贝塞尔通讯弧
    geom_path(
      data = curves_df,
      aes(x = x, y = y, group = edge_id, linewidth = lw, alpha = e_alpha),
      color = s_col, lineend = "round", linejoin = "round", show.legend = FALSE
    ) +
    # 2) 按细胞数比例缩放的彩色圆周节点（实心圆避免 color = NA 被误判缺失）
    geom_point(
      data = panel_nodes,
      aes(x = x, y = y, size = group_size, color = node_hex),
      shape = 16, show.legend = FALSE
    ) +
    # 3) 节点细胞亚群名称
    geom_text(
      data = panel_nodes,
      aes(x = lx, y = ly, label = cell_type, hjust = hjust, vjust = vjust),
      size = 3.55, color = "#111111", family = "sans"
    ) +
    # 4) 弧线上的通讯强度数值标注
    geom_text(
      data = elabels_df,
      aes(x = x, y = y, label = label),
      size = 3.35, color = "#111111", family = "sans"
    ) +
    scale_linewidth_identity() +
    scale_alpha_identity() +
    scale_color_identity() +
    scale_size_continuous(range = c(3.2, 9.8), limits = c(min(nodes_coord$group_size), max(nodes_coord$group_size))) +
    coord_equal(xlim = c(-1.55, 1.55), ylim = c(-1.42, 1.38), expand = FALSE, clip = "off") +
    labs(title = p_info$panel_title[1L]) +
    theme_void() +
    theme(
      plot.title = element_text(
        size = 11.5, hjust = 0.5, color = "#111111", family = "sans",
        margin = margin(t = 2, b = 2)
      ),
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin     = margin(4, 8, 4, 8)
    )
}

# 6. 组合 2×2 配对比较图并添加 C / F 组标 -------------------------------------
p_epi_nt <- build_shell_panel("epi_nt") + labs(tag = "C") +
  theme(plot.tag = element_text(size = 17, face = "bold", color = "#111111"),
        plot.tag.position = c(0.03, 0.99))

p_epi_pt <- build_shell_panel("epi_pt")

p_fib_pt <- build_shell_panel("fib_pt") + labs(tag = "F") +
  theme(plot.tag = element_text(size = 17, face = "bold", color = "#111111"),
        plot.tag.position = c(0.03, 0.99))

p_fib_mt <- build_shell_panel("fib_mt")

p_shell <- (p_epi_nt | p_fib_pt) / (p_epi_pt | p_fib_mt) +
  plot_layout(widths = c(1, 1), heights = c(1, 1)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

# 7. 导出高分辨率 PNG 与矢量 PDF ----------------------------------------------
fig_width  <- 9.8
fig_height <- 8.6

ragg::agg_png(
  filename = file.path(output_root, "preview.png"),
  width = fig_width, height = fig_height, units = "in", res = 300,
  background = "white"
)
print(p_shell)
invisible(dev.off())

grDevices::cairo_pdf(
  filename = file.path(output_root, "figure.pdf"),
  width = fig_width, height = fig_height, bg = "white"
)
print(p_shell)
invisible(dev.off())

message("Rendered 06-communication-shell successfully.")
