# 模块：km-risk-table
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "km-risk-table")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 0. 环境与输入输出 -------------------------------------------------------------
library(ggplot2)
library(survival)

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
input_csv <- file.path(root, "data", "failure-times.csv")
configuration_levels <- c("Standard", "Reinforced")
palette <- setNames(c("#E7B800", "#2E9FDF"), configuration_levels)
time_ticks <- seq(0, 1000, by = 250)

# 1. 读取合成的右删失观测 -------------------------------------------------------
observations <- read.csv(input_csv, stringsAsFactors = FALSE)
stopifnot(
  all(c("unit_id", "configuration", "time_days", "event") %in% names(observations)),
  !anyNA(observations), !anyDuplicated(observations$unit_id),
  setequal(unique(observations$configuration), configuration_levels),
  all(is.finite(observations$time_days) & observations$time_days >= 0),
  all(observations$event %in% 0:1)
)
observations$configuration <- factor(observations$configuration, levels = configuration_levels)

# 2. 拟合 Kaplan–Meier 曲线 ------------------------------------------------------
# 采用 Greenwood 方差和 log 变换区间，绘图时上下界均使用同一阶梯方向。
fit <- survfit(Surv(time_days, event) ~ configuration, data = observations,
               conf.int = 0.95, conf.type = "log")
km <- survminer::ggsurvplot(
  fit, data = observations,
  legend.title = "Configuration", legend.labs = configuration_levels,
  palette = unname(palette),
  xlab = "Time (days)", ylab = "Survival probability",
  xlim = range(time_ticks), break.x.by = diff(time_ticks)[1L], break.y.by = 0.25,
  censor = TRUE, censor.shape = 3, censor.size = 2.7,
  conf.int = TRUE, conf.int.style = "ribbon", conf.int.alpha = 0.22,
  surv.median.line = "hv", pval = TRUE, pval.size = 3.6,
  risk.table = "absolute", risk.table.title = "Number at risk", risk.table.fontsize = 3.8,
  ggtheme = theme_bw(base_size = 11), tables.theme = survminer::theme_cleantable(base_size = 11)
)

# 3. 核验在险计数和对齐 ---------------------------------------------------------
# 在刻度 t 尚未退出者为 time_days >= t，包括恰在该时点发生事件或删失的记录。
risk <- km$data.survtable
risk$configuration <- sub("^configuration=", "", as.character(risk$strata))
risk_expected <- vapply(seq_len(nrow(risk)), function(i) {
  sum(observations$configuration == risk$configuration[i] & observations$time_days >= risk$time[i])
}, integer(1L))
stopifnot(
  nrow(risk) == length(configuration_levels) * length(time_ticks),
  setequal(risk$configuration, configuration_levels),
  setequal(risk$time, time_ticks),
  !anyDuplicated(risk[c("configuration", "time")]),
  all(risk$n.risk == risk_expected)
)

# 风险表沿用主图的 x 坐标，保留空白边缘以容纳首尾两列数字。
curve_x <- ggplot_build(km$plot)$layout$panel_params[[1L]]$x
risk_x <- ggplot_build(km$table)$layout$panel_params[[1L]]$x
stopifnot(isTRUE(all.equal(curve_x$continuous_range, risk_x$continuous_range)))
figure <- patchwork::wrap_plots(km$plot, km$table, ncol = 1, heights = c(3.6, 1))

# 4. 从同一个图形对象导出预览和矢量图 -------------------------------------------
ggsave(file.path(output_root, "preview.png"), plot = figure, device = ragg::agg_png,
       width = 7.5, height = 6.0, dpi = 300, bg = "white")
ggsave(file.path(output_root, "figure.pdf"), plot = figure, device = grDevices::cairo_pdf,
       width = 7.5, height = 6.0, bg = "white")
print(risk[c("configuration", "time", "n.risk")], row.names = FALSE)
