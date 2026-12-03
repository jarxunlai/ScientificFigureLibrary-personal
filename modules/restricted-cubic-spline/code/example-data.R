# 模块：restricted-cubic-spline 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "restricted-cubic-spline-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 用途：模拟右删失的材料失效时间，以四节点限制性立方样条演示调整后 HR。
# 输出：data/spline-curve.csv、data/spline-knots.csv。

# ---- 0. 设置与路径 -----------------------------------------------------------
library(survival)
library(splines)

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
stopifnot(length(script_file) == 1L)
figure_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
data_dir <- .override_data_dir
dir.create(data_dir, showWarnings = FALSE)

set.seed(6120311)
n_samples <- 1000L
reference_score <- 48
knot_probs <- c(0.05, 0.35, 0.65, 0.95)

# ---- 1. 生成合成随访 ---------------------------------------------------------
# 制备工艺同时影响暴露评分和失效率。失效速率在低分处变化缓慢，高分处上升。
route_b <- rbinom(n_samples, 1L, prob = 0.40)
exposure_score <- rnorm(n_samples, mean = 47 + 5 * route_b, sd = 12)
score_scaled <- (exposure_score - reference_score) / 20
log_rate_ratio <- 0.54 * score_scaled + 0.21 * score_scaled^2 + 0.35 * route_b
failure_days <- rexp(n_samples, rate = 0.00125 * exp(log_rate_ratio))
censor_days <- runif(n_samples, min = 35, max = 510)
samples <- data.frame(
  exposure_score = exposure_score,
  route = factor(ifelse(route_b == 1L, "B", "A")),
  followup_days = pmin(failure_days, censor_days),
  failed = as.integer(failure_days <= censor_days)
)

# ---- 2. 用四个分位数节点拟合调整模型 -----------------------------------------
# ns() 的内外节点共同定义自然立方样条。最外侧两节点之外限制为线性尾部。
knot_scores <- unname(quantile(samples$exposure_score, probs = knot_probs))
cox_fit <- coxph(
  Surv(followup_days, failed) ~ ns(exposure_score,
    knots = knot_scores[2:3], Boundary.knots = knot_scores[c(1L, 4L)]
  ) + route,
  data = samples
)

# ---- 3. 计算相对于指定参照值的 HR 和点态置信区间 ------------------------------
# 画中央 98% 的暴露范围，并明确把参照点加入网格。
plot_range <- unname(quantile(samples$exposure_score, probs = c(0.01, 0.99)))
curve_scores <- sort(unique(c(seq(plot_range[1], plot_range[2], length.out = 241L), reference_score)))
new_samples <- data.frame(
  exposure_score = curve_scores,
  route = factor("A", levels = levels(samples$route))
)
model_terms <- model.matrix(cox_fit, data = new_samples)
reference_row <- match(reference_score, curve_scores)
contrasts <- sweep(model_terms, 2L, model_terms[reference_row, ], FUN = "-")
log_hr <- drop(contrasts %*% coef(cox_fit))
# 同一模型的两个预测相关，所以直接计算差值的方差。
se_log_hr <- sqrt(rowSums((contrasts %*% vcov(cox_fit)) * contrasts))
z_95 <- qnorm(0.975)

# ---- 4. 保存绘图输入 ---------------------------------------------------------
curve <- data.frame(
  exposure_score = curve_scores,
  hr = exp(log_hr),
  lower = exp(log_hr - z_95 * se_log_hr),
  upper = exp(log_hr + z_95 * se_log_hr),
  reference_score = reference_score
)
knots <- data.frame(quantile = knot_probs, exposure_score = knot_scores)
write.csv(curve, file.path(data_dir, "spline-curve.csv"), row.names = FALSE)
write.csv(knots, file.path(data_dir, "spline-knots.csv"), row.names = FALSE)
