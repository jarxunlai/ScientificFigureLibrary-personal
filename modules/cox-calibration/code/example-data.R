# 模块：cox-calibration 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "cox-calibration-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 用途：以独立模拟的材料试片队列演示 100 天 Cox 校准。
# 输出：data/calibration.csv，每行是一个队列的一个预测概率分组。

# ---- 0. 设置与路径 -----------------------------------------------------------
library(survival)

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
stopifnot(length(script_file) == 1L)
figure_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
data_dir <- .override_data_dir
dir.create(data_dir, showWarnings = FALSE)

set.seed(6120310)
horizon_days <- 100L
n_training <- 600L
n_validation <- 500L
quantile_probs <- c(0.2, 0.4, 0.6, 0.8)

# ---- 1. 生成两批独立的右删失随访记录 -----------------------------------------
# 试片的应力评分和涂层状态影响失效速率。验证批次的基准失效率较高，
# 用于展示新批次的校准可能偏移。删失时间独立生成。
simulate_cohort <- function(n, baseline_rate) {
  stress_score <- rnorm(n)
  coated <- rbinom(n, size = 1L, prob = 0.50)
  failure_days <- rexp(n, rate = baseline_rate * exp(0.50 * stress_score - 0.30 * coated))
  censor_days <- runif(n, min = 45, max = 240)
  data.frame(
    stress_score = stress_score,
    coated = coated,
    followup_days = pmin(failure_days, censor_days),
    failed = as.integer(failure_days <= censor_days)
  )
}
training <- simulate_cohort(n_training, baseline_rate = 0.00135)
validation <- simulate_cohort(n_validation, baseline_rate = 0.00160)

# ---- 2. 只用训练集拟合模型并计算两批试片的预测概率 ----------------------------
cox_fit <- coxph(Surv(followup_days, failed) ~ stress_score + coated, data = training)
base_hazard <- basehaz(cox_fit, centered = TRUE)
horizon_index <- findInterval(horizon_days, base_hazard$time)
stopifnot(horizon_index > 0L, horizon_days <= max(base_hazard$time))
hazard_at_horizon <- base_hazard$hazard[horizon_index]

cohorts <- list(Training = training, Validation = validation)
for (cohort in names(cohorts)) {
  sample <- cohorts[[cohort]]
  lp <- predict(cox_fit, newdata = sample, type = "lp", reference = "sample")
  sample$predicted <- exp(-hazard_at_horizon * exp(lp))
  cohorts[[cohort]] <- sample
}
# 两批共用训练预测的分组边界，验证集不参与拟合或确定分组边界。
group_breaks <- c(-Inf, quantile(cohorts$Training$predicted, quantile_probs), Inf)
group_ids <- seq_len(length(group_breaks) - 1L)

# ---- 3. 汇总绘图数据 ---------------------------------------------------------
# 横轴使用组内预测生存概率均值，纵轴使用对应的 Kaplan–Meier 生存概率。
# 蓝色误差条来自 KM 的点态 95% log-log 区间。
calibration <- lapply(names(cohorts), function(cohort) {
  sample <- cohorts[[cohort]]
  sample$group <- cut(sample$predicted, group_breaks, labels = group_ids)
  n_per_group <- tabulate(as.integer(sample$group), nbins = length(group_ids))
  stopifnot(all(n_per_group > 0L))

  km_fit <- survfit(Surv(followup_days, failed) ~ group, data = sample, conf.type = "log-log")
  km <- summary(km_fit, times = horizon_days)
  stopifnot(identical(as.character(km$strata), paste0("group=", group_ids)))

  data.frame(
    cohort = cohort,
    group = group_ids,
    horizon_days = horizon_days,
    n = n_per_group,
    predicted = unname(tapply(sample$predicted, sample$group, mean)),
    observed = km$surv,
    lower = km$lower,
    upper = km$upper
  )
})
write.csv(do.call(rbind, calibration), file.path(data_dir, "calibration.csv"), row.names = FALSE)
