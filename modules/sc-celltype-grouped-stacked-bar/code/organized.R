# =============================================================================
# 单细胞分组细胞构成比例柱状图（整合 100% 堆叠构成柱 & 分面水平百分比标注条双模式）
# 模式一：直观展示整体构成总和为 1 的组间堆叠份额变化
# 模式二：分面水平条形 + 右侧精确百分比数字标注，适合精细对比稀有亚群比例
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(RColorBrewer)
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

# ---- 模式一（主预览）：100% 竖向堆叠构成柱 ----------------------------------
mydata <- counts %>%
  group_by(Group, celltype) %>%
  summarise(Quantity = sum(n), .groups = "drop")
ctrl_order <- mydata %>% filter(Group == "Control") %>% arrange(Quantity) %>% pull(celltype)
mydata$Celltype <- factor(mydata$celltype, levels = ctrl_order)
my_colors <- setNames(colorRampPalette(brewer.pal(12, "Set3"))(nlevels(mydata$Celltype)), levels(mydata$Celltype))

p_stacked <- ggplot(mydata, aes(x = Group, y = Quantity, fill = Celltype)) +
  geom_col(position = "fill", alpha = 0.78, width = 0.68) +
  scale_fill_manual(values = my_colors) +
  labs(x = "Group", y = "Proportion", fill = "") +
  theme_bw(base_family = "serif") +
  theme(
    axis.title = element_text(size = 16, color = "black", face = "bold"),
    axis.text = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11, color = "black", face = "bold"),
    panel.grid = element_blank()
  )

ggsave(file.path(out_dir, "stacked_proportion_vertical.png"), p_stacked, width = 8.5, height = 7.2, dpi = 300, bg = "white")

# ---- 模式二：按组水平分面百分比条形 + 右侧精确数值标签 -----------------------
horiz_df <- counts %>%
  group_by(Group, celltype) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  group_by(Group) %>%
  mutate(pct = 100 * n / sum(n), label = sprintf("%.2f%%", pct)) %>%
  ungroup()
horiz_order <- horiz_df %>% filter(Group == "Control") %>% arrange(desc(pct)) %>% pull(celltype)
horiz_df$Cell <- factor(horiz_df$celltype, levels = horiz_order)
pal_horiz <- c(
  "B-cells" = "#E4D5EA", "cardiomyocyte cells" = "#6B3FA0", "NK-cells" = "#C65A12",
  "Pericyte" = "#9ECFC8", "T-cells" = "#D4A017", "smooth muscle cells" = "#E39B1A",
  "myeloid cells" = "#D46A8A", "Endothelial cells" = "#3D8B4A", "Fibroblasts" = "#6B7BB5"
)

p_horiz <- ggplot(horiz_df, aes(x = pct, y = Cell)) +
  geom_col(aes(fill = Cell), width = 0.72) +
  geom_text(aes(x = pct + 1.2, label = label), hjust = 0, size = 3.1, fontface = "bold") +
  facet_wrap(~ Group) +
  scale_fill_manual(values = pal_horiz, guide = "none") +
  coord_cartesian(xlim = c(0, 100), clip = "off") +
  labs(x = "Cell Fraction (%)", y = "Cell Type") +
  theme_minimal(base_size = 12) +
  theme(
    panel.border = element_rect(color = "grey60", fill = NA),
    panel.grid = element_blank(),
    axis.title = element_text(size = 11, face = "bold"),
    axis.text = element_text(size = 10, face = "bold", colour = "black"),
    strip.text = element_text(size = 12, face = "bold"),
    plot.margin = margin(8, 30, 8, 8)
  )

ggsave(file.path(out_dir, "faceted_horizontal_fraction.png"), p_horiz, width = 8.4, height = 5.0, dpi = 300, bg = "white")
message("wrote stacked and horizontal fraction plots")
