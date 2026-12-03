# 模块：km-risk-table 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "km-risk-table-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 0. 定位示例数据的输出目录 -----------------------------------------------------
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
figure_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
data_dir <- .override_data_dir
dir.create(data_dir, showWarnings = FALSE)

# 1. 模拟两种组件的故障和观测截止时间 -------------------------------------------
# 这些独立的虚构观测用于演示右删失。event = 1 表示观察到故障。
set.seed(20261208)
configuration <- rep(c("Standard", "Reinforced"), c(120L, 105L))
median_days <- c(Standard = 315, Reinforced = 510)
failure_day <- ceiling(rexp(length(configuration), log(2) / median_days[configuration]))
last_observed_day <- sample(190:1000, length(configuration), replace = TRUE)

observations <- data.frame(
  unit_id = sprintf("U%03d", seq_along(configuration)),
  configuration = configuration,
  time_days = pmin(failure_day, last_observed_day),
  event = as.integer(failure_day <= last_observed_day)
)

# 2. 写入绘图输入 ---------------------------------------------------------------
write.csv(observations, file.path(data_dir, "failure-times.csv"), row.names = FALSE)
