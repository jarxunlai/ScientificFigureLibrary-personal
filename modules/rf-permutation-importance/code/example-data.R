# 模块：rf-permutation-importance 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "rf-permutation-importance-data")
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

# 2. 固定随机种子，生成土壤多样性随机森林置换重要性示例表
set.seed(20261203)

importance_df <- data.frame(
  predictor = c(
    "Soil organic carbon",
    "Soil pH",
    "Mean annual precipitation",
    "Total nitrogen",
    "Plant species richness",
    "Soil moisture content",
    "Available phosphorus",
    "Mean annual temperature",
    "Bulk density"
  ),
  inc_mse_pct = c(36.8, 29.4, 23.1, 21.4, 20.6, 19.2, 17.6, 16.1, 13.8),
  p_value = c(0.002, 0.002, 0.004, 0.006, 0.008, 0.018, 0.026, 0.041, 0.142),
  stringsAsFactors = FALSE
)
importance_df$sig_label <- ifelse(
  importance_df$p_value < 0.01, "**",
  ifelse(importance_df$p_value < 0.05, "*", "")
)

# 3. 生成训练集与测试集的观测值-预测值对比示例表（土壤多样性指数 Shannon H'）
n_train <- 120L
n_test <- 50L

obs_train <- sort(round(pmin(pmax(rnorm(n_train, mean = 3.95, sd = 0.72), 2.15), 5.65), 3))
pred_train <- round(0.18 + 0.955 * obs_train + rnorm(n_train, mean = 0, sd = 0.21), 3)

obs_test <- sort(round(pmin(pmax(rnorm(n_test, mean = 3.92, sd = 0.74), 2.20), 5.60), 3))
pred_test <- round(0.32 + 0.915 * obs_test + rnorm(n_test, mean = 0, sd = 0.31), 3)

predictions_df <- data.frame(
  sample_id = c(sprintf("TR_%03d", seq_len(n_train)), sprintf("TE_%03d", seq_len(n_test))),
  split = c(rep("Train", n_train), rep("Test", n_test)),
  observed = c(obs_train, obs_test),
  predicted = c(pred_train, pred_test),
  stringsAsFactors = FALSE
)

# 4. 写出标准 CSV 文件
write.csv(importance_df, file.path(data_dir, "rf_importance.csv"), row.names = FALSE)
write.csv(predictions_df, file.path(data_dir, "rf_predictions.csv"), row.names = FALSE)
