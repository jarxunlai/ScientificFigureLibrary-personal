# 模块：shap-global-importance 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "shap-global-importance-data")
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

# 2. 固定随机种子，生成 8 个连续临床生物标志物的合成样本与 SHAP 归因值
set.seed(20261205)
n_samples <- 160L
sample_ids <- sprintf("S%03d", seq_len(n_samples))

# 构造各连续指标的潜变量与真实量纲示例值（全部独立合成，不含真实患者数据）
z_sbp <- c(rnorm(65, -0.95, 0.38), rnorm(75, 0.45, 0.42), rnorm(20, 1.85, 0.36))
val_sbp <- round(128 + 18 * z_sbp, 1)
shap_sbp <- round(0.72 * z_sbp + rnorm(n_samples, 0, 0.11), 4)

z_scr <- rgamma(n_samples, shape = 2.6, rate = 2.6) - 1.0
val_scr <- round(pmax(0.55, 0.95 + 0.42 * z_scr), 2)
shap_scr <- round(0.56 * z_scr + 0.16 * pmax(z_scr, 0)^2 + rnorm(n_samples, 0, 0.08), 4)

z_glu <- rnorm(n_samples, 0, 1.0)
val_glu <- round(pmax(3.8, 5.6 + 1.15 * z_glu), 2)
shap_glu <- round(0.37 * z_glu + rnorm(n_samples, 0, 0.07), 4)

# 保护性指标：HDL 胆固醇越高，风险 SHAP 越低（负向关系）
z_hdl <- rnorm(n_samples, 0, 1.0)
val_hdl <- round(pmax(0.65, 1.35 + 0.32 * z_hdl), 2)
shap_hdl <- round(-0.30 * z_hdl + rnorm(n_samples, 0, 0.065), 4)

z_bmi <- rnorm(n_samples, 0, 1.0)
val_bmi <- round(pmax(17.5, 25.2 + 3.8 * z_bmi), 1)
shap_bmi <- round(0.22 * z_bmi + rnorm(n_samples, 0, 0.055), 4)

z_age <- runif(n_samples, -1.65, 1.65)
val_age <- round(58 + 11 * z_age, 1)
shap_age <- round(0.15 * z_age + rnorm(n_samples, 0, 0.045), 4)

# 右偏炎症指标：高 CRP 产生明显正向长尾
z_crp <- rgamma(n_samples, shape = 1.6, rate = 1.6) - 1.0
val_crp <- round(pmax(0.2, 2.4 + 3.2 * (z_crp + 1.0)), 2)
shap_crp <- round(0.12 * z_crp + 0.06 * pmax(z_crp, 0)^1.7 + rnorm(n_samples, 0, 0.03), 4)

# 轻度保护性指标：血红蛋白
z_hgb <- rnorm(n_samples, 0, 1.0)
val_hgb <- round(pmax(95, 138 + 14 * z_hgb), 1)
shap_hgb <- round(-0.055 * z_hgb + rnorm(n_samples, 0, 0.022), 4)

shap_df <- data.frame(
  sample_id = rep(sample_ids, times = 8L),
  feature = rep(c(
    "Systolic blood pressure",
    "Serum creatinine",
    "Fasting glucose",
    "HDL cholesterol",
    "Body mass index",
    "Age at enrollment",
    "C-reactive protein",
    "Hemoglobin"
  ), each = n_samples),
  feature_value = c(val_sbp, val_scr, val_glu, val_hdl, val_bmi, val_age, val_crp, val_hgb),
  shap_value = c(shap_sbp, shap_scr, shap_glu, shap_hdl, shap_bmi, shap_age, shap_crp, shap_hgb),
  stringsAsFactors = FALSE
)

# 3. 写出标准 CSV 文件
write.csv(shap_df, file.path(data_dir, "shap_values.csv"), row.names = FALSE)
