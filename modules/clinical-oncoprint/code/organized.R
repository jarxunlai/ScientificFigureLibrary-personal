# 模块：clinical-oncoprint
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "clinical-oncoprint")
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

# 2. 读取数据与定义视觉映射 --------------------------------------------------
genes_df <- read.csv(file.path(data_dir, "genes.csv"), stringsAsFactors = FALSE)
samples_df <- read.csv(file.path(data_dir, "samples.csv"), stringsAsFactors = FALSE)
variants_df <- read.csv(file.path(data_dir, "variants.csv"), stringsAsFactors = FALSE)
tmb_df <- read.csv(file.path(data_dir, "tmb.csv"), stringsAsFactors = FALSE)

variant_colors <- c(
  "Missense Mutation" = "#589E4A",
  "Frame Shift Ins"   = "#7E4F9A",
  "Frame Shift Del"   = "#4E79A7",
  "In Frame Del"      = "#F0DF78",
  "Nonsense Mutation" = "#B8292F",
  "In Frame Ins"      = "#A64B4B",
  "Splice Site"       = "#E58632",
  "Multi Hit"         = "#141414",
  "Pathway"           = "#5C646D"
)

variant_priority <- c(
  "Nonsense Mutation",
  "Frame Shift Del",
  "Frame Shift Ins",
  "Splice Site",
  "In Frame Del",
  "In Frame Ins",
  "Missense Mutation"
)

bar_stack_order <- c(
  "Missense Mutation",
  "Frame Shift Del",
  "Nonsense Mutation",
  "Splice Site",
  "Frame Shift Ins",
  "In Frame Del",
  "In Frame Ins",
  "Multi Hit",
  "Pathway"
)

track_specs <- list(
  list(col = "biopsy_type",     label = "Biopsy Type",
       palette = c("FF" = "#B59DC4", "FFPE" = "#BA8B57")),
  list(col = "sox11_ihc",       label = "SOX11 IHC",
       palette = c("N/A" = "#C5C5C5", "Negative" = "#E6D73A", "Positive" = "#4A48A0")),
  list(col = "tp53_ihc",        label = "TP53 IHC",
       palette = c("N/A" = "#C5C5C5", "Negative" = "#5A9BD4", "Positive" = "#C0282D")),
  list(col = "ki67_counts",     label = "Ki-67 Counts",
       palette = c("N/A" = "#C5C5C5", "Negative" = "#7B5AA6", "Positive" = "#589E4A")),
  list(col = "primary_regimen", label = "Primary Regimen",
       palette = c("N/A" = "#C5C5C5", "No" = "#E8D035", "Yes" = "#DF7F28")),
  list(col = "age",             label = "Age",
       palette = c("<60" = "#9DC496", ">=60" = "#A85850", "N/A" = "#C5C5C5")),
  list(col = "clinical_stage",  label = "Clinical Stage",
       palette = c("Early" = "#8A8D3B", "Late" = "#7A2060", "N/A" = "#C5C5C5")),
  list(col = "biological_sex",  label = "Biological Sex",
       palette = c("Female" = "#F1B2B2", "Male" = "#7BB3D9", "N/A" = "#C5C5C5"))
)

# 3. 整理通路行序、瀑布式样本排序与单元格汇总 --------------------------------
n_samples <- nrow(samples_df)

# 按每基因受累样本数降序排列通路内基因，并在每组末尾插入加粗通路汇总行
gene_counts <- variants_df |>
  distinct(sample, gene) |>
  count(gene, name = "n_alt")

genes_ordered <- genes_df |>
  left_join(gene_counts, by = "gene") |>
  mutate(n_alt = replace_na(n_alt, 0L)) |>
  arrange(pathway_order, desc(n_alt), gene)

pathway_list <- genes_ordered |>
  distinct(pathway, pathway_order) |>
  arrange(pathway_order) |>
  pull(pathway)

row_meta_list <- lapply(pathway_list, function(pw) {
  sub_genes <- genes_ordered |> filter(pathway == pw)
  rbind(
    data.frame(row_id = sub_genes$gene, label = sub_genes$gene,
               pathway = pw, is_pathway = FALSE, stringsAsFactors = FALSE),
    data.frame(row_id = paste0("PW::", pw), label = pw,
               pathway = pw, is_pathway = TRUE, stringsAsFactors = FALSE)
  )
})
row_meta <- do.call(rbind, row_meta_list)
n_rows <- nrow(row_meta)
row_meta$y <- rev(seq_len(n_rows))

# 瀑布式样本排序（高频基因优先，无变异样本置于最右侧）
sample_gene_present <- variants_df |>
  distinct(sample, gene) |>
  mutate(flag = 1L)

top_sort_genes <- genes_ordered |>
  arrange(desc(n_alt), pathway_order) |>
  pull(gene)

mat_bin <- matrix(0L, nrow = n_samples, ncol = length(top_sort_genes),
                  dimnames = list(samples_df$sample, top_sort_genes))
for (k in seq_len(nrow(sample_gene_present))) {
  mat_bin[sample_gene_present$sample[k], sample_gene_present$gene[k]] <- 1L
}
total_genes_hit <- rowSums(mat_bin)
# 使用分层字典序：按基因频次顺序逐列排布，同时让有变异样本严格排在无变异样本左侧
sort_df <- as.data.frame(mat_bin)
sort_keys <- c(list(total_genes_hit > 0L),
               lapply(seq_len(min(18L, ncol(mat_bin))), function(j) sort_df[[j]]),
               list(total_genes_hit))
sample_order_idx <- do.call(order, c(sort_keys, list(decreasing = TRUE)))
sample_levels <- samples_df$sample[sample_order_idx]
sample_x_map <- setNames(seq_len(n_samples), sample_levels)

# 统计总体受累样本数与比例
altered_samples <- unique(variants_df$sample)
n_altered_total <- length(altered_samples)
pct_altered_total <- 100 * n_altered_total / n_samples

# 汇总每个 (sample, gene) 单元：区分单次命中、同型多命中与异型双命中（内嵌小矩形）
cell_summary <- variants_df |>
  mutate(prio = match(variant, variant_priority)) |>
  arrange(sample, gene, prio) |>
  group_by(sample, gene) |>
  summarise(
    n_hits = n(),
    n_unique = n_distinct(variant),
    primary_var = first(variant),
    secondary_var = if (n_distinct(variant) >= 2L) unique(variant)[2L] else NA_character_,
    .groups = "drop"
  ) |>
  mutate(
    outer_fill = case_when(
      n_hits >= 2L & n_unique == 1L ~ "Multi Hit",
      n_hits >= 3L ~ "Multi Hit",
      TRUE ~ primary_var
    ),
    inner_fill = ifelse(n_hits == 2L & n_unique >= 2L, secondary_var, NA_character_),
    bar_type = ifelse(n_hits >= 2L, "Multi Hit", primary_var),
    x = sample_x_map[sample],
    y = row_meta$y[match(gene, row_meta$row_id)]
  )

# 通路汇总行受累单元
pathway_hits <- variants_df |>
  inner_join(genes_df |> select(gene, pathway), by = "gene") |>
  distinct(sample, pathway) |>
  mutate(
    row_id = paste0("PW::", pathway),
    x = sample_x_map[sample],
    y = row_meta$y[match(row_id, row_meta$row_id)],
    fill_type = "Pathway"
  )

# 构建所有基因行背景浅灰网格
bg_gene_rows <- row_meta |> filter(!is_pathway)
bg_grid <- expand.grid(
  x = seq_len(n_samples),
  y = bg_gene_rows$y,
  KEEP.OUT.ATTRS = FALSE
)
pw_strips <- row_meta |> filter(is_pathway)

# 4. 面板一：顶部 TMB 堆叠柱状图 ---------------------------------------------
tmb_stack_levels <- c(
  "In Frame Ins", "In Frame Del", "Frame Shift Ins",
  "Frame Shift Del", "Splice Site", "Nonsense Mutation", "Missense Mutation"
)
tmb_plot_df <- tmb_df |>
  mutate(
    x = sample_x_map[sample],
    variant = factor(variant, levels = tmb_stack_levels)
  )
tmb_totals <- tmb_plot_df |>
  group_by(sample) |>
  summarise(total = sum(count), .groups = "drop")
max_tmb <- max(tmb_totals$total)

main_title_str <- sprintf(
  "Altered in %d (%.2f%%) of %d samples (Coh-1)",
  n_altered_total, pct_altered_total, n_samples
)

p_tmb <- ggplot(tmb_plot_df, aes(x = x, y = count, fill = variant)) +
  geom_col(width = 0.82, show.legend = FALSE) +
  annotate(
    "text",
    x = -11.5,
    y = max_tmb * 0.5,
    label = "Tumor Mutation\nBurden (TMB)",
    angle = 90,
    size = 2.85,
    lineheight = 0.92,
    color = "black"
  ) +
  scale_fill_manual(values = variant_colors) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(
    breaks = c(0, max_tmb),
    expand = c(0, 0)
  ) +
  coord_cartesian(
    xlim = c(0.5, n_samples + 0.5),
    ylim = c(0, max_tmb * 1.04),
    clip = "off"
  ) +
  labs(
    title = main_title_str,
    y = NULL,
    x = NULL
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 12, hjust = 0.5,
                              margin = margin(b = 6)),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    axis.line.y = element_line(color = "#222222", linewidth = 0.45),
    axis.ticks.y = element_line(color = "#222222", linewidth = 0.45),
    plot.margin = margin(t = 6, r = 2, b = 3, l = 4)
  )

# 5. 面板二：中央通路分组突变矩阵 ---------------------------------------------
y_label_exprs <- lapply(seq_len(n_rows), function(i) {
  txt <- row_meta$label[i]
  if (row_meta$is_pathway[i]) bquote(bold(.(txt))) else bquote(italic(.(txt)))
})
y_label_exprs <- do.call(c, lapply(y_label_exprs, as.expression))

inner_tiles <- cell_summary |> filter(!is.na(inner_fill))

p_mat <- ggplot() +
  # 基因行浅灰背景格子
  geom_tile(
    data = bg_grid,
    aes(x = x, y = y),
    fill = "#E2E2E2",
    width = 0.78,
    height = 0.78
  ) +
  # 通路汇总行浅底边框条带
  geom_rect(
    data = pw_strips,
    aes(xmin = 0.5, xmax = n_samples + 0.5, ymin = y - 0.44, ymax = y + 0.44),
    fill = "#F4F4F4",
    color = "#525A62",
    linewidth = 0.32
  ) +
  # 通路受累深灰条块
  geom_tile(
    data = pathway_hits,
    aes(x = x, y = y, fill = fill_type),
    width = 0.76,
    height = 0.78,
    show.legend = FALSE
  ) +
  # 基因外层变异色块
  geom_tile(
    data = cell_summary,
    aes(x = x, y = y, fill = outer_fill),
    width = 0.78,
    height = 0.78,
    show.legend = FALSE
  ) +
  # 异型双命中内嵌叠加矩形
  geom_tile(
    data = inner_tiles,
    aes(x = x, y = y, fill = inner_fill),
    width = 0.56,
    height = 0.40,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = variant_colors) +
  scale_x_continuous(limits = c(0.5, n_samples + 0.5), expand = c(0, 0)) +
  scale_y_continuous(
    limits = c(0.42, n_rows + 0.58),
    breaks = row_meta$y,
    labels = y_label_exprs,
    expand = c(0, 0)
  ) +
  labs(x = NULL, y = NULL) +
  theme_void(base_size = 9) +
  theme(
    axis.text.y = element_text(size = 6.6, color = "black", hjust = 1,
                               margin = margin(r = 3)),
    plot.margin = margin(t = 1, r = 2, b = 2, l = 4)
  )

# 6. 面板三：右侧突变频率 (%) 与堆叠横向样本数条形图 --------------------------
gene_bar_counts <- cell_summary |>
  count(y, bar_type, name = "n")

pathway_bar_counts <- pathway_hits |>
  count(y, name = "n") |>
  mutate(bar_type = "Pathway")

bar_df <- bind_rows(gene_bar_counts, pathway_bar_counts) |>
  mutate(bar_type = factor(bar_type, levels = bar_stack_order)) |>
  arrange(y, bar_type) |>
  group_by(y) |>
  mutate(
    x1 = cumsum(n),
    x0 = x1 - n
  ) |>
  ungroup()

row_totals <- bar_df |>
  group_by(y) |>
  summarise(total = sum(n), .groups = "drop") |>
  right_join(row_meta |> select(y, is_pathway), by = "y") |>
  mutate(
    total = replace_na(total, 0L),
    pct_label = sprintf("%d%%", round(100 * total / n_samples))
  )

max_bar <- max(row_totals$total)
bar_xmin <- -max_bar * 0.21
bar_xmax <- max_bar * 1.05

# 顶部 "No. of samples" 坐标轴子图（置于第一行第二列，与 p_bar 横坐标严格对齐）
p_bar_axis <- ggplot() +
  geom_segment(
    aes(x = 0, xend = max_bar, y = 0.04, yend = 0.04),
    color = "#222222", linewidth = 0.45
  ) +
  geom_segment(
    aes(x = c(0, max_bar), xend = c(0, max_bar), y = 0.04, yend = 0.14),
    color = "#222222", linewidth = 0.45
  ) +
  annotate("text", x = 0, y = 0.20, label = "0",
           size = 2.8, vjust = 0, hjust = 0.5, color = "black") +
  annotate("text", x = max_bar, y = 0.20, label = as.character(max_bar),
           size = 2.8, vjust = 0, hjust = 0.5, color = "black") +
  annotate("text", x = max_bar * 0.5, y = 0.47, label = "No. of samples",
           size = 3.4, vjust = 0, hjust = 0.5, color = "black") +
  scale_x_continuous(limits = c(bar_xmin, bar_xmax), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.35), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(t = 6, r = 4, b = 1, l = 0))

p_bar <- ggplot() +
  geom_text(
    data = row_totals,
    aes(x = -max_bar * 0.04, y = y, label = pct_label),
    hjust = 1, size = 2.25, color = "#111111"
  ) +
  geom_rect(
    data = bar_df,
    aes(xmin = x0, xmax = x1, ymin = y - 0.37, ymax = y + 0.37, fill = bar_type),
    show.legend = FALSE
  ) +
  scale_fill_manual(values = variant_colors) +
  scale_x_continuous(limits = c(bar_xmin, bar_xmax), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.42, n_rows + 0.58), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(t = 1, r = 4, b = 2, l = 0))

# 7. 面板四：底部 8 条临床/IHC 注释轨与右侧轨名 ------------------------------
n_tracks <- length(track_specs)
clin_palette <- unlist(lapply(track_specs, function(sp) {
  setNames(unname(sp$palette), paste0(sp$label, "::", names(sp$palette)))
}))

clin_long <- bind_rows(lapply(seq_along(track_specs), function(i) {
  sp <- track_specs[[i]]
  data.frame(
    sample = samples_df$sample,
    x = sample_x_map[samples_df$sample],
    track = sp$label,
    y = n_tracks - i + 1L,
    fill_key = paste0(sp$label, "::", samples_df[[sp$col]]),
    stringsAsFactors = FALSE
  )
}))

track_label_df <- data.frame(
  y = rev(seq_len(n_tracks)),
  label = vapply(track_specs, `[[`, character(1), "label"),
  stringsAsFactors = FALSE
)

p_clin <- ggplot(clin_long, aes(x = x, y = y, fill = fill_key)) +
  geom_tile(width = 0.94, height = 0.88, show.legend = FALSE) +
  scale_fill_manual(values = clin_palette) +
  scale_x_continuous(limits = c(0.5, n_samples + 0.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.45, n_tracks + 0.55), expand = c(0, 0)) +
  theme_void() +
  theme(plot.margin = margin(t = 2, r = 2, b = 4, l = 4))

p_clin_labels <- ggplot(track_label_df, aes(x = 0.02, y = y, label = label)) +
  geom_text(hjust = 0, size = 2.65, color = "black") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.45, n_tracks + 0.55), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(t = 2, r = 4, b = 4, l = 0))

# 8. 面板五：右侧多区块图例（独立坐标排版，避免截断或重叠） -------------------
build_legend_df <- function() {
  headers <- list()
  items <- list()
  y_cur <- 98.5

  # Mutation Type 双列排布
  headers[[length(headers) + 1L]] <- data.frame(x = 0.2, y = y_cur, label = "Mutation Type")
  y_cur <- y_cur - 2.6
  left_mut <- c("Missense Mutation", "Frame Shift Ins", "Frame Shift Del",
                "In Frame Del", "Nonsense Mutation")
  right_mut <- c("In Frame Ins", "Splice Site", "Multi Hit", "Pathway")

  for (i in seq_along(left_mut)) {
    items[[length(items) + 1L]] <- data.frame(
      x = 0.45, y = y_cur - (i - 1) * 2.15,
      label = left_mut[i], fill = unname(variant_colors[left_mut[i]])
    )
  }
  for (i in seq_along(right_mut)) {
    items[[length(items) + 1L]] <- data.frame(
      x = 5.45, y = y_cur - (i - 1) * 2.15,
      label = right_mut[i], fill = unname(variant_colors[right_mut[i]])
    )
  }
  y_cur <- y_cur - length(left_mut) * 2.15 - 2.3

  # 8 个临床/IHC 区块依次纵排
  for (sp in track_specs) {
    headers[[length(headers) + 1L]] <- data.frame(x = 0.2, y = y_cur, label = sp$label)
    y_cur <- y_cur - 2.35
    nms <- names(sp$palette)
    for (j in seq_along(nms)) {
      items[[length(items) + 1L]] <- data.frame(
        x = 0.45, y = y_cur - (j - 1) * 2.1,
        label = nms[j], fill = unname(sp$palette[j])
      )
    }
    y_cur <- y_cur - length(nms) * 2.1 - 2.1
  }

  list(
    headers = do.call(rbind, headers),
    items = do.call(rbind, items)
  )
}

leg_data <- build_legend_df()

p_legend <- ggplot() +
  geom_text(
    data = leg_data$headers,
    aes(x = x, y = y, label = label),
    hjust = 0, vjust = 0.5, fontface = "bold", size = 2.75, color = "#111111"
  ) +
  geom_point(
    data = leg_data$items,
    aes(x = x + 0.12, y = y),
    shape = 15, size = 2.3, color = leg_data$items$fill
  ) +
  geom_text(
    data = leg_data$items,
    aes(x = x + 0.52, y = y, label = label),
    hjust = 0, vjust = 0.5, size = 2.55, color = "#222222"
  ) +
  scale_x_continuous(limits = c(0, 10.2), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(t = 2, r = 6, b = 4, l = 4))

# 9. 使用 patchwork 拼合整图并输出 PNG 与 PDF ---------------------------------
layout_design <- c(
  area(t = 1, l = 1, b = 1, r = 1), # p_tmb
  area(t = 1, l = 2, b = 1, r = 2), # p_bar_axis
  area(t = 2, l = 1, b = 2, r = 1), # p_mat
  area(t = 2, l = 2, b = 2, r = 2), # p_bar
  area(t = 3, l = 1, b = 3, r = 1), # p_clin
  area(t = 3, l = 2, b = 3, r = 2), # p_clin_labels
  area(t = 2, l = 3, b = 3, r = 3)  # p_legend
)

final_plot <- wrap_plots(
  p_tmb,
  p_bar_axis,
  p_mat,
  p_bar,
  p_clin,
  p_clin_labels,
  p_legend,
  design = layout_design,
  widths = c(6.6, 2.0, 2.7),
  heights = c(1.25, 7.6, 1.15)
) +
  plot_annotation(
    theme = theme(
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(t = 6, r = 8, b = 6, l = 6)
    )
  )

out_png <- file.path(output_root, "preview.png")
out_pdf <- file.path(output_root, "figure.pdf")

ragg::agg_png(out_png, width = 12.2, height = 9.4, units = "in", res = 300, background = "white")
print(final_plot)
dev.off()

grDevices::cairo_pdf(out_pdf, width = 12.2, height = 9.4, bg = "white")
print(final_plot)
dev.off()
