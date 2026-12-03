# 模块：genomic-coverage-tracks 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "genomic-coverage-tracks-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 1. 定位脚本与数据目录
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE))
} else {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}
data_dir <- .override_data_dir
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

# 2. 定义合成基因组窗口（chr2: 86,784,500-86,808,500，示例位点 CD8A）与 10 种细胞类型
set.seed(20261204)

region_start <- 86784500
region_end <- 86808500

cell_types <- c(
  "pDC",
  "Dendritic cell",
  "CD14+ Monocytes",
  "B cell",
  "CD4 Memory",
  "CD4 Naive",
  "CD8 Naive",
  "CD8 effector",
  "Double negative T cell",
  "NK dim"
)

# 定义开放染色质峰中心、宽度与各细胞类型基础强度权重
peaks_spec <- data.frame(
  peak_id = paste0("P", 1:8),
  start = c(86785500, 86786150, 86790800, 86793600, 86794850, 86804550, 86807150, 86808050),
  end   = c(86786020, 86786920, 86791650, 86794400, 86795650, 86805420, 86807850, 86808420),
  stringsAsFactors = FALSE
)
peaks_spec$center <- (peaks_spec$start + peaks_spec$end) / 2
peaks_spec$sd <- (peaks_spec$end - peaks_spec$start) / 3.4

# 各细胞类型在 8 个峰上的相对开放强度（CD8 T / DNT / NK 高开放，髓系与 B 细胞低背景）
peak_amp <- rbind(
  "pDC"                    = c(10,  12,  26,   8,   6,   8,  10,   6),
  "Dendritic cell"         = c(12,  14,  18,  10,   8,  10,  12,   8),
  "CD14+ Monocytes"        = c( 6,   8,  10,   6,   5,   8,   7,   5),
  "B cell"                 = c( 8,  10,  12,   7,   6,  10,   9,   6),
  "CD4 Memory"             = c(18,  26,  16,  14,  10,  14,  16,  10),
  "CD4 Naive"              = c(14,  20,  14,  10,   8,  12,  14,   8),
  "CD8 Naive"              = c(148, 122,  58,  78,  34,  38,  46,  24),
  "CD8 effector"           = c(112, 168,  96,  62,  38,  34,  42,  22),
  "Double negative T cell" = c( 96, 132,  68,  44,  26,  30,  36,  18),
  "NK dim"                 = c( 28, 118,  32,  22,  16,  18,  26,  14)
)

# 3. 生成归一化覆盖度曲线数据（每 60 bp 一个点）
positions <- seq(region_start, region_end, by = 60)
cov_list <- lapply(cell_types, function(ct) {
  y <- rep(0, length(positions))
  amps <- peak_amp[ct, ]
  for (k in seq_len(nrow(peaks_spec))) {
    y <- y + amps[k] * exp(-0.5 * ((positions - peaks_spec$center[k]) / peaks_spec$sd[k])^2)
    # 叠加次级肩峰模拟真实 ATAC 覆盖轮廓
    y <- y + 0.28 * amps[k] * exp(-0.5 * ((positions - (peaks_spec$center[k] + 150)) / (peaks_spec$sd[k] * 0.65))^2)
  }
  # 叠加稀疏背景小波动
  noise <- rgamma(length(positions), shape = 0.35, rate = 0.45) * 2.2
  y <- pmin(pmax(y + noise - 0.8, 0), 190)
  data.frame(
    cell_type = ct,
    position = positions,
    signal = round(y, 2),
    stringsAsFactors = FALSE
  )
})
coverage_df <- do.call(rbind, cov_list)

# 4. 生成单细胞 RNA 表达分布数据（与右侧小提琴图一一对应）
expr_params <- list(
  "pDC"                    = list(p_zero = 0.42, mean = 0.65, sd = 0.38),
  "Dendritic cell"         = list(p_zero = 0.48, mean = 0.72, sd = 0.42),
  "CD14+ Monocytes"        = list(p_zero = 0.84, mean = 0.45, sd = 0.35),
  "B cell"                 = list(p_zero = 0.80, mean = 0.50, sd = 0.36),
  "CD4 Memory"             = list(p_zero = 0.72, mean = 0.62, sd = 0.44),
  "CD4 Naive"              = list(p_zero = 0.78, mean = 0.55, sd = 0.40),
  "CD8 Naive"              = list(p_zero = 0.08, mean = 1.62, sd = 0.45),
  "CD8 effector"           = list(p_zero = 0.10, mean = 1.72, sd = 0.48),
  "Double negative T cell" = list(p_zero = 0.14, mean = 1.48, sd = 0.52),
  "NK dim"                 = list(p_zero = 0.22, mean = 1.05, sd = 0.46)
)

expr_list <- lapply(cell_types, function(ct) {
  prm <- expr_params[[ct]]
  n_cells <- 220L
  is_zero <- runif(n_cells) < prm$p_zero
  vals <- ifelse(is_zero, rgamma(n_cells, shape = 0.6, rate = 8), rnorm(n_cells, prm$mean, prm$sd))
  vals <- round(pmin(pmax(vals, 0), 2.95), 3)
  data.frame(
    cell_type = ct,
    expression = vals,
    stringsAsFactors = FALSE
  )
})
expression_df <- do.call(rbind, expr_list)

# 5. 生成单细胞片段稀疏瓦片数据（每类细胞 60 个代表性单细胞 × 240 bp 窗口，仅保留 count > 0）
bin_width <- 240
bin_starts <- seq(region_start, region_end - bin_width, by = bin_width)
bin_centers <- bin_starts + bin_width / 2

frag_list <- lapply(cell_types, function(ct) {
  # 计算每个 bin 的基础片段到达率
  amps <- peak_amp[ct, ]
  lambda_bin <- rep(0.008, length(bin_centers))
  for (k in seq_len(nrow(peaks_spec))) {
    lambda_bin <- lambda_bin + (amps[k] / 210) * exp(-0.5 * ((bin_centers - peaks_spec$center[k]) / (peaks_spec$sd[k] * 1.15))^2)
  }
  # 为 60 个单细胞生成稀疏片段计数（按总片段数降序模拟 top cells）
  n_cells <- 60L
  cell_depth <- seq(1.45, 0.55, length.out = n_cells)
  rows <- vector("list", n_cells)
  for (ci in seq_len(n_cells)) {
    cnt <- rpois(length(bin_centers), lambda = lambda_bin * cell_depth[ci])
    cnt <- pmin(cnt, 6L)
    nz <- which(cnt > 0L)
    if (length(nz) > 0L) {
      rows[[ci]] <- data.frame(
        cell_type = ct,
        cell_rank = ci,
        bin_center = bin_centers[nz],
        fragment_count = cnt[nz],
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
})
fragments_df <- do.call(rbind, frag_list)

# 6. 生成基因外显子/内含子注释表（CD8A 负链结构）
gene_exons_df <- data.frame(
  gene = "CD8A",
  strand = "-",
  feature = c("utr3", "exon", "exon", "exon", "exon", "exon", "utr5"),
  start = c(86784800, 86785050, 86789420, 86790350, 86790880, 86801520, 86807550),
  end   = c(86785050, 86786180, 86789650, 86790650, 86791680, 86801720, 86808180),
  stringsAsFactors = FALSE
)

# 7. 生成顺式调控峰-启动子连接弧数据（含相关性 score）
links_df <- data.frame(
  link_id = paste0("L", 1:4),
  start = c(86785750, 86786450, 86785900, 86786550),
  end   = c(86804980, 86794000, 86791220, 86807500),
  score = c(0.92, 0.76, 0.58, 0.34),
  stringsAsFactors = FALSE
)

# 8. 写出所有标准 CSV 文件
write.csv(coverage_df, file.path(data_dir, "coverage_tracks.csv"), row.names = FALSE)
write.csv(expression_df, file.path(data_dir, "gene_expression.csv"), row.names = FALSE)
write.csv(fragments_df, file.path(data_dir, "fragment_tiles.csv"), row.names = FALSE)
write.csv(gene_exons_df, file.path(data_dir, "gene_annotations.csv"), row.names = FALSE)
write.csv(peaks_spec[, c("peak_id", "start", "end")], file.path(data_dir, "peaks.csv"), row.names = FALSE)
write.csv(links_df, file.path(data_dir, "cis_links.csv"), row.names = FALSE)
