# 模块：treatment-swimmer
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "treatment-swimmer")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 1. 加载包与解析路径 --------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ragg)
  library(grid)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) >= 1L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = TRUE)))
  }
  normalizePath(getwd(), mustWork = TRUE)
}

script_dir <- get_script_dir()
root <- if (basename(script_dir) == "code") dirname(script_dir) else script_dir
data_dir <- file.path(root, "data")

# 2. 读取数据与定义视觉配色方案 ----------------------------------------------
patients_df <- read.csv(file.path(data_dir, "patients.csv"), stringsAsFactors = FALSE)
segments_df <- read.csv(file.path(data_dir, "segments.csv"), stringsAsFactors = FALSE)
events_df <- read.csv(file.path(data_dir, "events.csv"), stringsAsFactors = FALSE)

treatment_colors <- c(
  "CDK4/6i + ET" = "#ED6A6A",
  "PARPi" = "#6B93C6",
  "Treatment lines between CDK4/6i and PARPi" = "#C8C8C8"
)

response_colors <- c(
  "Stable disease" = "#7F91A1",
  "Partial response" = "#A6CFE3",
  "Complete response" = "#FFFFFF"
)

stop_colors <- c(
  "Toxicity / MD preference" = "#A8A8A8",
  "Progression" = "#222222"
)

annot_specs <- list(
  list(col = "previous_platinum", x = 1L,
       palette = c("Yes" = "#14A657", "No" = "#BCE0C5")),
  list(col = "endocrine_agent",   x = 2L,
       palette = c("Fulvestrant" = "#A849C7", "Aromatase inhibitor" = "#DFC0E8")),
  list(col = "cdk_agent",         x = 3L,
       palette = c("Palbociclib" = "#F3E1DC", "Abemaciclib" = "#C97A6A", "Ribociclib" = "#8C4134")),
  list(col = "brca2_zygosity",    x = 4L,
       palette = c("LOH" = "#DE3F9A", "No LOH" = "#F6C6DD", "NE" = "#FFFFFF")),
  list(col = "treatment_line",    x = 5L,
       palette = c("1" = "#DCEAF7", "2" = "#7EAED6", "3+" = "#2378A9"))
)

# 3. 排序患者泳道（按 CDK4/6i + ET 时长由上到下递增） -------------------------
cdk_order <- segments_df |>
  filter(treatment == "CDK4/6i + ET") |>
  group_by(patient) |>
  summarise(cdk_dur = max(end), .groups = "drop")

total_spans <- segments_df |>
  group_by(patient) |>
  summarise(total_end = max(end), .groups = "drop")

patient_order <- patients_df |>
  left_join(cdk_order, by = "patient") |>
  left_join(total_spans, by = "patient") |>
  arrange(cdk_dur, total_end) |>
  mutate(y = rev(seq_len(n())))

n_patients <- nrow(patient_order)
y_map <- setNames(patient_order$y, patient_order$patient)

segments_plot <- segments_df |>
  mutate(y = y_map[patient])

spine_plot <- patient_order |>
  select(patient, y, total_end)

events_plot <- events_df |>
  mutate(y = y_map[patient])

resp_events <- events_plot |> filter(event_group == "Response")
stop_events <- events_plot |> filter(event_group == "Stop")
ongoing_events <- events_plot |> filter(event_group == "Ongoing")

# 4. 面板一：左侧 5 列离散方格注释矩阵 ---------------------------------------
annot_palette <- unlist(lapply(annot_specs, function(sp) {
  setNames(unname(sp$palette), paste0(sp$col, "::", names(sp$palette)))
}))

annot_long <- bind_rows(lapply(annot_specs, function(sp) {
  data.frame(
    patient = patient_order$patient,
    x = sp$x,
    y = patient_order$y,
    fill_key = paste0(sp$col, "::", patient_order[[sp$col]]),
    stringsAsFactors = FALSE
  )
}))

p_annot <- ggplot(annot_long, aes(x = x, y = y, fill = fill_key)) +
  geom_tile(
    width = 0.68,
    height = 0.68,
    color = "#333333",
    linewidth = 0.42,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = annot_palette) +
  scale_x_continuous(limits = c(0.45, 5.55), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.3, n_patients + 0.7), expand = c(0, 0)) +
  theme_void() +
  theme(plot.margin = margin(t = 8, r = 3, b = 4, l = 10))

# 5. 面板二：右侧多线治疗泳道图 + 右上角三区块图例 ----------------------------
x_max_axis <- max(85, ceiling(max(spine_plot$total_end) + 4))

# 构造右上角留白区域的三区块图例坐标（与上方泳道保持充足安全间距）
leg_x0 <- 53.5

leg_treat_rects <- data.frame(
  xmin = leg_x0,
  xmax = leg_x0 + 2.3,
  ymin = c(30.9, 29.1, 27.3) - 0.42,
  ymax = c(30.9, 29.1, 27.3) + 0.42,
  fill = unname(treatment_colors[c(
    "CDK4/6i + ET",
    "PARPi",
    "Treatment lines between CDK4/6i and PARPi"
  )]),
  stringsAsFactors = FALSE
)

leg_treat_labels <- data.frame(
  x = leg_x0 + 2.9,
  y = c(30.9, 29.1, 26.85),
  label = c(
    "CDK4/6i + ET",
    "PARPi",
    "Treatment lines between\nCDK4/6i and PARPi"
  ),
  stringsAsFactors = FALSE
)

leg_stop_pts <- data.frame(
  x = leg_x0 + 1.15,
  y = c(21.4, 19.7),
  color = unname(stop_colors[c("Toxicity / MD preference", "Progression")]),
  label = c("Toxicity / MD preference", "Progression"),
  stringsAsFactors = FALSE
)

leg_resp_pts <- data.frame(
  x = leg_x0 + 1.15,
  y = c(13.3, 11.6, 9.9),
  fill = unname(response_colors[c(
    "Stable disease",
    "Partial response",
    "Complete response"
  )]),
  label = c("Stable disease", "Partial response", "Complete response"),
  stringsAsFactors = FALSE
)

p_swim <- ggplot() +
  # 治疗方案条带
  geom_rect(
    data = segments_plot,
    aes(xmin = start, xmax = end, ymin = y - 0.30, ymax = y + 0.30, fill = treatment),
    show.legend = FALSE
  ) +
  # 贯穿每条泳道中心的黑色时间轴细线
  geom_segment(
    data = spine_plot,
    aes(x = 0, xend = total_end, y = y, yend = y),
    color = "#222222",
    linewidth = 0.52
  ) +
  # 持续治疗中右向箭头
  geom_segment(
    data = ongoing_events,
    aes(x = month, xend = month + 2.5, y = y, yend = y),
    color = "#111111",
    linewidth = 0.52,
    arrow = arrow(length = unit(0.14, "cm"), type = "open")
  ) +
  # 停药原因菱形标记
  geom_point(
    data = stop_events,
    aes(x = month, y = y, color = event),
    shape = 18,
    size = 2.65,
    show.legend = FALSE
  ) +
  # 最佳疗效圆形标记
  geom_point(
    data = resp_events,
    aes(x = month, y = y, fill = event),
    shape = 21,
    size = 2.55,
    color = "#4A4A4A",
    stroke = 0.28,
    show.legend = FALSE
  ) +
  # x = 0 基线竖线
  geom_segment(
    aes(x = 0, xend = 0, y = 0.3, yend = n_patients + 0.7),
    color = "#222222",
    linewidth = 0.45
  ) +
  # --- 右侧图例区块 1：Treatment ---
  annotate("text", x = leg_x0, y = 33.1, label = "Treatment",
           hjust = 0, vjust = 0.5, fontface = "bold", size = 3.55, color = "black") +
  geom_rect(
    data = leg_treat_rects,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = leg_treat_rects$fill,
    color = NA
  ) +
  geom_text(
    data = leg_treat_labels,
    aes(x = x, y = y, label = label),
    hjust = 0, vjust = 0.5, size = 3.3, lineheight = 1.08, color = "#111111"
  ) +
  # --- 右侧图例区块 2：Reason for stop ---
  annotate("text", x = leg_x0, y = 23.4, label = "Reason for stop",
           hjust = 0, vjust = 0.5, fontface = "bold", size = 3.55, color = "black") +
  geom_point(
    data = leg_stop_pts,
    aes(x = x, y = y),
    shape = 18, size = 3.4, color = leg_stop_pts$color
  ) +
  geom_text(
    data = leg_stop_pts,
    aes(x = leg_x0 + 2.9, y = y, label = label),
    hjust = 0, vjust = 0.5, size = 3.3, color = "#111111"
  ) +
  geom_segment(
    aes(x = leg_x0 + 0.3, xend = leg_x0 + 2.0, y = 18.0, yend = 18.0),
    color = "#111111", linewidth = 0.55,
    arrow = arrow(length = unit(0.13, "cm"), type = "open")
  ) +
  annotate("text", x = leg_x0 + 2.9, y = 18.0, label = "Ongoing",
           hjust = 0, vjust = 0.5, size = 3.3, color = "#111111") +
  # --- 右侧图例区块 3：Best achieved response ---
  annotate("text", x = leg_x0, y = 15.3, label = "Best achieved response",
           hjust = 0, vjust = 0.5, fontface = "bold", size = 3.55, color = "black") +
  geom_point(
    data = leg_resp_pts,
    aes(x = x, y = y),
    shape = 21, size = 3.4, fill = leg_resp_pts$fill, color = "#222222", stroke = 0.5
  ) +
  geom_text(
    data = leg_resp_pts,
    aes(x = leg_x0 + 2.9, y = y, label = label),
    hjust = 0, vjust = 0.5, size = 3.3, color = "#111111"
  ) +
  scale_fill_manual(values = c(treatment_colors, response_colors)) +
  scale_color_manual(values = stop_colors) +
  scale_x_continuous(
    limits = c(0, x_max_axis),
    breaks = seq(0, 80, by = 20),
    expand = c(0, 0)
  ) +
  scale_y_continuous(limits = c(0.3, n_patients + 0.7), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Time (months)", y = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.title.x = element_text(size = 11, color = "black", margin = margin(t = 6)),
    axis.text.x = element_text(size = 9.5, color = "black"),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line.x = element_line(color = "#222222", linewidth = 0.45),
    axis.ticks.x = element_line(color = "#222222", linewidth = 0.45),
    plot.margin = margin(t = 8, r = 14, b = 4, l = 2)
  )

# 6. 面板三：底部 5 区块注释图例（横向均分、零重叠） --------------------------
col_x <- c(3.5, 22.0, 44.5, 65.5, 83.0)

bottom_items <- bind_rows(
  data.frame(
    bx = col_x[1], y = c(4.6, 2.3),
    fill = unname(annot_specs[[1]]$palette[c("Yes", "No")]),
    label = c("Yes", "No"), is_expr = FALSE, stringsAsFactors = FALSE
  ),
  data.frame(
    bx = col_x[2], y = c(4.6, 2.3),
    fill = unname(annot_specs[[2]]$palette[c("Fulvestrant", "Aromatase inhibitor")]),
    label = c("Fulvestrant", "Aromatase\ninhibitor"), is_expr = FALSE, stringsAsFactors = FALSE
  ),
  data.frame(
    bx = col_x[3], y = c(4.6, 2.3, 0.0),
    fill = unname(annot_specs[[3]]$palette[c("Palbociclib", "Abemaciclib", "Ribociclib")]),
    label = c("Palbociclib", "Abemaciclib", "Ribociclib"), is_expr = FALSE, stringsAsFactors = FALSE
  ),
  data.frame(
    bx = col_x[4], y = c(4.6, 2.3, 0.0),
    fill = unname(annot_specs[[4]]$palette[c("LOH", "No LOH", "NE")]),
    label = c("LOH", "No LOH", "NE"), is_expr = FALSE, stringsAsFactors = FALSE
  ),
  data.frame(
    bx = col_x[5], y = c(4.6, 2.3, 0.0),
    fill = unname(annot_specs[[5]]$palette[c("1", "2", "3+")]),
    label = c("1", "2", "3^'+'"), is_expr = c(FALSE, FALSE, TRUE), stringsAsFactors = FALSE
  )
)

plain_items <- bottom_items |> filter(!is_expr)
expr_items <- bottom_items |> filter(is_expr)

p_bottom_legend <- ggplot() +
  # 5 组标题（含斜体 BRCA2）
  annotate("text", x = col_x[1], y = 7.45, label = "Previous\nplatinum",
           hjust = 0, vjust = 0.5, fontface = "bold", size = 3.45, lineheight = 1.05) +
  annotate("text", x = col_x[2], y = 7.45, label = "Endocrine\nagent",
           hjust = 0, vjust = 0.5, fontface = "bold", size = 3.45, lineheight = 1.05) +
  annotate("text", x = col_x[3], y = 7.45, label = "CDK4/6i\nagent",
           hjust = 0, vjust = 0.5, fontface = "bold", size = 3.45, lineheight = 1.05) +
  annotate("text", x = col_x[4], y = 8.20, label = "bolditalic('BRCA2')", parse = TRUE,
           hjust = 0, vjust = 0.5, size = 3.45) +
  annotate("text", x = col_x[4], y = 6.65, label = "zygosity",
           hjust = 0, vjust = 0.5, fontface = "bold", size = 3.45) +
  annotate("text", x = col_x[5], y = 7.45, label = "Treatment line\nCDK4/6i",
           hjust = 0, vjust = 0.5, fontface = "bold", size = 3.45, lineheight = 1.05) +
  # 统一带细框方格色块
  geom_point(
    data = bottom_items,
    aes(x = bx + 0.9, y = y),
    shape = 22,
    size = 4.6,
    fill = bottom_items$fill,
    color = "#333333",
    stroke = 0.45
  ) +
  geom_text(
    data = plain_items,
    aes(x = bx + 3.2, y = ifelse(grepl("\n", label), y - 0.45, y), label = label),
    hjust = 0, vjust = 0.5, size = 3.25, lineheight = 1.05, color = "#111111"
  ) +
  geom_text(
    data = expr_items,
    aes(x = bx + 3.2, y = y + 0.08, label = label),
    parse = TRUE, hjust = 0, vjust = 0.5, size = 3.25, color = "#111111"
  ) +
  scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-1.4, 9.6), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(t = 6, r = 10, b = 8, l = 10))

# 7. 使用 patchwork 组合并输出 PNG 与 PDF ------------------------------------
top_panel <- (p_annot | p_swim) + plot_layout(widths = c(1.08, 7.42))

final_plot <- (top_panel / p_bottom_legend) +
  plot_layout(heights = c(7.35, 1.85)) +
  plot_annotation(
    theme = theme(
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(t = 6, r = 6, b = 6, l = 6)
    )
  )

out_png <- file.path(output_root, "preview.png")
out_pdf <- file.path(output_root, "figure.pdf")

ragg::agg_png(out_png, width = 8.8, height = 9.0, units = "in", res = 300, background = "white")
print(final_plot)
dev.off()

grDevices::cairo_pdf(out_pdf, width = 8.8, height = 9.0, bg = "white")
print(final_plot)
dev.off()
