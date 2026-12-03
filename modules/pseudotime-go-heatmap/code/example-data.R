# 模块：pseudotime-go-heatmap 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "pseudotime-go-heatmap-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 1. 定位示例数据目录 ---------------------------------------------------------
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0L) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE))
} else {
  file.path(getwd(), "code")
}
data_dir <- .override_data_dir
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

# 2. 构造早/中/晚期三簇连续拟时序模拟表达矩阵 ---------------------------------
# 完全独立构造的合成单细胞拟时序演示数据（增殖 -> 迁移重塑 -> 分化黏附），
# 基因名、簇大小与 GO 主题均为示例设置，不含任何真实研究或病原数据。
set.seed(161206)

cluster_sizes <- c(58L, 59L, 47L)
pseudotime <- seq(0, 1, length.out = 120L)
n_genes <- sum(cluster_sizes)
gene_order <- seq_len(n_genes)

gene_table <- data.frame(
  gene = sprintf("SynthGene_%03d", gene_order),
  cluster = rep(seq_along(cluster_sizes), cluster_sizes),
  row_order = gene_order,
  stringsAsFactors = FALSE
)

# 按三簇构造与参考图相近的拟时序峰值分布：
# Cluster1 起点高表达；Cluster2 中段持续高表达；Cluster3 终点高表达
sim_mat <- matrix(0, nrow = n_genes, ncol = length(pseudotime))
for (g in seq_len(n_genes)) {
  cl <- gene_table$cluster[g]
  if (cl == 1L) {
    pk <- runif(1, -0.02, 0.08)
    wd <- runif(1, 0.07, 0.16)
    base_curve <- 1.35 * exp(-0.5 * ((pseudotime - pk) / wd)^2) - 0.35 * pseudotime
  } else if (cl == 2L) {
    pk <- runif(1, 0.38, 0.72)
    wd <- runif(1, 0.22, 0.38)
    early_drop <- -1.15 * exp(-0.5 * ((pseudotime - 0.0) / runif(1, 0.07, 0.13))^2)
    base_curve <- 0.85 * exp(-0.5 * ((pseudotime - pk) / wd)^2) + early_drop
  } else {
    pk <- runif(1, 0.93, 1.03)
    wd <- runif(1, 0.08, 0.17)
    base_curve <- 1.40 * exp(-0.5 * ((pseudotime - pk) / wd)^2) + 0.18 * pseudotime
  }
  phase <- runif(1, 0, 2 * pi)
  ripple <- 0.10 * sin(2 * pi * pseudotime + phase) + 0.05 * cos(4 * pi * pseudotime + phase)
  sim_mat[g, ] <- base_curve + ripple
}

# 按每个簇内部峰值位置轻微排序，使热图带自然平滑过渡
for (cl in seq_along(cluster_sizes)) {
  idx <- which(gene_table$cluster == cl)
  peak_pos <- apply(sim_mat[idx, , drop = FALSE], 1, which.max)
  ord <- order(peak_pos)
  sim_mat[idx, ] <- sim_mat[idx[ord], , drop = FALSE]
}

expression_z <- t(scale(t(sim_mat)))
expression_z <- pmax(pmin(expression_z, 2.2), -2.2)

expression_data <- data.frame(
  gene = rep(gene_table$gene, each = length(pseudotime)),
  cluster = rep(gene_table$cluster, each = length(pseudotime)),
  row_order = rep(gene_table$row_order, each = length(pseudotime)),
  pseudotime = rep(pseudotime, times = n_genes),
  z_score = round(c(t(expression_z)), 4),
  stringsAsFactors = FALSE
)

# 3. 构造各簇代表性基因卡片与富集 GO 生物学过程示例表 -------------------------
cluster_meta <- data.frame(
  cluster = 1:3,
  cluster_label = c("Cluster1", "Cluster2", "Cluster3"),
  gene_count = cluster_sizes,
  rep_genes_line1 = c("Mki67 Top2a", "Actb Vim Cfl1", "Epcam Cdh1"),
  rep_genes_line2 = c("Cdk1 Pcna Ccnb1", "Rhoa Rac1", "Krt8 Gata3"),
  stringsAsFactors = FALSE
)

go_terms <- data.frame(
  cluster = rep(1:3, c(4L, 4L, 3L)),
  term_order = c(1:4, 1:4, 1:3),
  go_term = c(
    "mitotic cell cycle phase transition",
    "regulation of DNA replication",
    "positive regulation of chromosome segregation",
    "regulation of nuclear division",
    "positive regulation of cell migration",
    "actin filament bundle organization",
    "regulation of cytoskeleton remodeling",
    "cell-substrate junction assembly",
    "epithelial cell differentiation",
    "extracellular matrix organization",
    "regulation of cell-cell adhesion"
  ),
  stringsAsFactors = FALSE
)

# 4. 写入 CSV 数据文件 --------------------------------------------------------
write.csv(expression_data, file.path(data_dir, "expression.csv"), row.names = FALSE)
write.csv(cluster_meta, file.path(data_dir, "cluster_meta.csv"), row.names = FALSE)
write.csv(go_terms, file.path(data_dir, "go_terms.csv"), row.names = FALSE)
