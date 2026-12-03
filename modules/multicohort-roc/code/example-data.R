# 模块：multicohort-roc 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "multicohort-roc-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 1. 定位示例数据输出目录 -----------------------------------------------------
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0L) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE))
} else {
  file.path(getwd(), "code")
}
figure_dir <- dirname(script_dir)
data_dir <- .override_data_dir
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

# 2. 生成多队列二分类评分示例数据 ---------------------------------------------
# 完全独立生成的合成数据：模拟按划分（Train/Test/Validation）与地区（Region A/B/C）
# 分层的二分类模型风险评分，用于演示多曲线 ROC 比较图。
set.seed(20261209)

# 为保持与参考图接近的阶梯颗粒度与高区分度（AUC 约 0.90-0.97），设定适中样本量与分离度
cohort_grid <- expand.grid(
  split = c("Train", "Test", "Validation"),
  region = c("Region A", "Region B", "Region C"),
  outcome = c(0L, 1L),
  stringsAsFactors = FALSE
)

n_per_cell <- 18L
rows_list <- vector("list", nrow(cohort_grid))

split_sep <- c(Train = 1.62, Test = 2.25, Validation = 2.08)
region_sep <- c("Region A" = -0.05, "Region B" = -0.25, "Region C" = 0.25)

for (i in seq_len(nrow(cohort_grid))) {
  sp <- cohort_grid$split[i]
  rg <- cohort_grid$region[i]
  oc <- cohort_grid$outcome[i]
  primary_flag <- rbinom(n_per_cell, size = 1L, prob = 0.78)
  sep <- split_sep[[sp]] + region_sep[[rg]] + 0.14 * primary_flag
  mu <- ifelse(oc == 1L, 0.5 * sep, -0.5 * sep)
  sc <- round(rnorm(n_per_cell, mean = mu, sd = 0.95), 3)
  rows_list[[i]] <- data.frame(
    outcome = rep(oc, n_per_cell),
    score = sc,
    baseline_negative = primary_flag,
    split = rep(sp, n_per_cell),
    region = rep(rg, n_per_cell),
    stringsAsFactors = FALSE
  )
}

observations <- do.call(rbind, rows_list)
observations$sample_id <- sprintf("S%04d", seq_len(nrow(observations)))
observations <- observations[, c("sample_id", "outcome", "score", "baseline_negative", "split", "region")]

# 3. 写入 CSV 数据文件 --------------------------------------------------------
write.csv(observations, file.path(data_dir, "scores.csv"), row.names = FALSE)
