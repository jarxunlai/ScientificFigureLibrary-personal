# =============================================================================
# 单细胞 GO 富集彗星图（合并多细胞群叠加版 overlay 与按群分面版 facet）
# 尾长与线宽渐变编码 -log10(pvalue)，圆形彗星头内标注通路富集基因数 Count
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ggforce)
  library(ragg)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg, winslash = "/", mustWork = TRUE)) else normalizePath(getwd(), winslash = "/", mustWork = TRUE)
root <- if (basename(script_dir) == "code") dirname(script_dir) else script_dir

input_csv <- file.path(root, "data", "enrichment_comet.csv")
out_dir <- file.path(root, "output", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. 读取富集结果长表并排定细胞群与通路顺序 ------------------------------
dt <- read_csv(input_csv, show_col_types = FALSE)
cluster_levels <- c(
  "Macrophages", "ILC1/NK cells", "Endothelial cells", "Epithelial cells",
  "T cells", "Fibroblasts", "Mast cells", "Smooth muscle cells",
  "Cycling macrophages", "B cells", "Lymphatic endothelial cells"
)
dt <- dt %>%
  mutate(Cluster = factor(Cluster, levels = cluster_levels)) %>%
  arrange(pvalue, Cluster)
dt$Description <- factor(dt$Description, levels = unique(dt$Description))

colors <- c(
  "Macrophages" = "#B0C4DE", "Mast cells" = "#FF69B4", "Endothelial cells" = "#FFB6C1",
  "ILC1/NK cells" = "#FFFFE0", "B cells" = "#ADD8E6", "T cells" = "#90EE90",
  "Fibroblasts" = "#FFA07A", "Smooth muscle cells" = "#D3D3D3", "Epithelial cells" = "#D8BFD8",
  "Cycling macrophages" = "#E6E6FA", "Lymphatic endothelial cells" = "#FFD700"
)

# ---- 2. 模式一：多细胞群同轴叠加彗星图（overlay） ---------------------------
p_overlay <- ggplot(dt) +
  geom_link(
    aes(x = 0, y = Description, xend = -log10(pvalue), yend = Description,
        alpha = after_stat(index), color = Cluster, linewidth = after_stat(index)),
    n = 500, show.legend = TRUE
  ) +
  geom_point(aes(x = -log10(pvalue), y = Description), color = "black", fill = "white", size = 6, shape = 21) +
  geom_text(aes(x = -log10(pvalue), y = Description, label = Count), size = 3, nudge_x = 0.05) +
  scale_color_manual(values = colors, breaks = cluster_levels) +
  labs(x = "-Log10 Pvalue", y = NULL) +
  theme_classic() +
  theme(
    panel.grid = element_blank(), legend.position = "right", legend.box = "vertical",
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.text = element_text(face = "bold"), axis.title = element_text(size = 13)
  )

ggsave(file.path(out_dir, "enrich_comet_overlay.png"), p_overlay, width = 15, height = 8, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "enrich_comet_overlay.pdf"), p_overlay, width = 15, height = 8, bg = "white")

# ---- 3. 模式二：按细胞群分面彗星图（facet） ---------------------------------
p_facet <- ggplot(dt) +
  geom_link(
    aes(x = 0, y = Description, xend = -log10(pvalue), yend = Description,
        alpha = after_stat(index), color = Cluster, linewidth = after_stat(index)),
    n = 500, show.legend = FALSE
  ) +
  geom_point(aes(x = -log10(pvalue), y = Description), color = "black", fill = "white", size = 6, shape = 21) +
  geom_text(aes(x = -log10(pvalue), y = Description, label = Count), size = 3, nudge_x = 0.05) +
  facet_wrap(~ Cluster, scales = "free", ncol = 2) +
  scale_color_manual(values = colors, breaks = cluster_levels) +
  labs(x = "-Log10 Pvalue", y = NULL) +
  theme_classic() +
  theme(
    panel.grid = element_blank(), legend.position = "none",
    strip.text = element_text(face = "bold.italic"),
    strip.background = element_rect(fill = "white", colour = "black", linewidth = 0.4),
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.text = element_text(face = "bold"), axis.title = element_text(size = 13)
  )

ggsave(file.path(out_dir, "enrich_comet_facet.png"), p_facet, width = 16, height = 10, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "enrich_comet_facet.pdf"), p_facet, width = 16, height = 10, bg = "white")
message("wrote overlay and facet comet plots")
