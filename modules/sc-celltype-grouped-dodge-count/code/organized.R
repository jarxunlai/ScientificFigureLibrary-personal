# =============================================================================
# 单细胞分组与样本级细胞绝对数并列柱状图（整合按疾病组并列 & 按单样本分面并列双模式）
# 柱顶直接标注千分位细胞计数，按细胞类型总体丰度由低到高排列
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(forcats)
  library(scales)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg, winslash = "/", mustWork = TRUE)) else normalizePath(getwd(), winslash = "/", mustWork = TRUE)
root <- if (basename(script_dir) %in% c("code", "validation")) dirname(script_dir) else script_dir
out_dir <- file.path(root, "output", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

counts <- read.csv(file.path(root, "data/example-counts-csv.csv"), stringsAsFactors = FALSE)
stopifnot(all(c("Sample_ID", "Group", "celltype", "n") %in% names(counts)))
counts$Group <- factor(counts$Group, levels = c("Control", "HF"))
ord <- counts %>% group_by(celltype) %>% summarise(n = sum(n), .groups = "drop") %>% arrange(n) %>% pull(celltype)

# ---- 模式一（主预览）：按实验组（Group）汇总并列 dodge 柱 -------------------
group_df <- counts %>%
  group_by(Group, celltype) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  mutate(celltype = factor(celltype, levels = ord))

p_group <- ggplot(group_df, aes(x = celltype, y = n, fill = Group)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.7, color = "white", linewidth = 0.3) +
  geom_text(aes(label = comma(n)), position = position_dodge(width = 0.7), vjust = -0.35, size = 3.3, color = "grey25", fontface = "bold") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = c("Control" = "#2166AC", "HF" = "#B2182B"), name = "Group") +
  labs(title = "Absolute Cell Counts by Cell Type", subtitle = "Dodged by group (Control vs HF)", x = "Cell type", y = "Cell count") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey70", fill = NA, linewidth = 0.6),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "grey30"),
    axis.title = element_text(face = "bold", color = "grey20"),
    plot.title = element_text(face = "bold", size = 16, color = "grey15")
  )

ggsave(file.path(out_dir, "dodged_counts_by_group.png"), p_group, width = 10, height = 6.5, dpi = 300, bg = "white")

# ---- 模式二：按单样本（Sample_ID）分面并列 dodge 柱 -------------------------
sample_df <- counts %>%
  group_by(Group, Sample_ID, celltype) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  group_by(Sample_ID) %>%
  mutate(total_n = sum(n)) %>%
  ungroup() %>%
  mutate(celltype = factor(celltype, levels = ord))
sample_order <- sample_df %>% distinct(Sample_ID, Group, total_n) %>% arrange(Group, desc(total_n)) %>% pull(Sample_ID)
sample_df$Sample_ID <- factor(sample_df$Sample_ID, levels = sample_order)
pal_samples <- c("HDCM5" = "#2166AC", "HDCM7" = "#67A9CF", "HDCM1" = "#67001F", "HDCM3" = "#B2182B", "HDCM4" = "#D6604D", "HDCM6" = "#F4A582", "HDCM8" = "#FDDBC7")

p_sample <- ggplot(sample_df, aes(x = celltype, y = n, fill = Sample_ID)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.8, color = "white", linewidth = 0.25) +
  geom_text(aes(label = comma(n)), position = position_dodge(width = 0.8), vjust = -0.4, size = 2.6, color = "grey25") +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = pal_samples, name = "Sample") +
  labs(title = "Absolute Cell Counts by Cell Type", subtitle = "Dodged by sample across Control and HF groups", x = "Cell type", y = "Cell count") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
    panel.spacing.x = unit(0.8, "cm"),
    panel.border = element_rect(color = "grey70", fill = NA, linewidth = 0.6),
    strip.text.x = element_text(face = "bold", size = 14, color = "grey20"),
    strip.background = element_rect(fill = "grey92", color = NA),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "grey30"),
    axis.title = element_text(face = "bold", color = "grey20"),
    plot.title = element_text(face = "bold", size = 16, color = "grey15")
  )

ggsave(file.path(out_dir, "dodged_counts_by_sample.png"), p_sample, width = 12, height = 6.5, dpi = 300, bg = "white")
message("wrote group and sample dodged count plots")
