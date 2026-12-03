# 模块：ligand-receptor-dotplot 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "ligand-receptor-dotplot-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 1. 环境与路径解析 -----------------------------------------------------------
resolve_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

script_dir  <- resolve_script_dir()
project_dir <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = FALSE)
data_dir    <- .override_data_dir
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
})

# 2. 固定随机种子与行列有序因子 -----------------------------------------------
set.seed(20261203)

cell_pairs <- c(
  "Arg1_Mac.Th17",
  "Cxcr2_Neu.Th17",
  "Ly6c2_Mono.Th17",
  "TECs.Th17",
  "TECs_injured.Th17",
  "TECs_Profibrotic.Th17",
  "Th17.Arg1_Mac",
  "Th17.Cxcr2_Neu",
  "Th17.Ly6c2_Mono",
  "Th17.TECs",
  "Th17.TECs_injured",
  "Th17.TECs_Profibrotic"
)

# 自底向上排列的配体-受体对（非重点调控对 Ccl2_Ccr10 标记为 non_focal）
lr_meta <- tibble(
  lr_pair = c(
    "Il17 receptor AC_Il17a",
    "Egfr_Tgfb1",
    "Ccl24_Ccr2",
    "Ccl2_Ccr10",
    "Ccl2_Ccr2",
    "Ccr2_Ccl7",
    "Tgfb1_aVb6 complex",
    "Tgfb3_Tgfbeta receptor1",
    "Ccr2_Ccl8",
    "Cxcr6_Cxcl16",
    "Il18 receptor_Il18"
  ),
  lr_order = 1:11,
  is_focal = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE)
)

# 3. 构造全网格背景底噪与特征热点合成数据 -------------------------------------
dot_df <- expand_grid(
  cell_pair = cell_pairs,
  lr_pair   = lr_meta$lr_pair
) |>
  mutate(
    col_idx    = match(cell_pair, cell_pairs),
    row_idx    = match(lr_pair, lr_meta$lr_pair),
    # 默认低显著性背景点
    neg_log10p = round(runif(n(), 0.08, 0.36), 3),
    scaled_exp = round(runif(n(), -0.85, -0.10), 3)
  )

# 按行列特征设置与参考图格局一致的合成信号热点（明显区分进/出 Th17 的配体-受体模块）
set_cell <- function(df, lr, cp, nlp, exp_val) {
  idx <- which(df$lr_pair == lr & df$cell_pair == cp)
  df$neg_log10p[idx] <- nlp
  df$scaled_exp[idx] <- exp_val
  df
}

# 背景区域微调（表达趋势分化，仍保持不显著小点）
dot_df <- dot_df |>
  mutate(
    scaled_exp = case_when(
      lr_pair %in% c("Il17 receptor AC_Il17a", "Egfr_Tgfb1") & col_idx <= 5 ~ round(runif(n(), 0.15, 0.72), 3),
      lr_pair %in% c("Il17 receptor AC_Il17a", "Egfr_Tgfb1") & col_idx >= 7 ~ round(runif(n(), -1.15, -0.55), 3),
      lr_pair == "Ccl24_Ccr2" & col_idx %in% 2:5 ~ round(runif(n(), 0.05, 0.65), 3),
      lr_pair == "Ccl2_Ccr10" & col_idx == 1 ~ 1.85,
      lr_pair == "Ccl2_Ccr10" & col_idx %in% 2:3 ~ round(runif(n(), 0.35, 0.80), 3),
      lr_pair == "Ccl2_Ccr2"  & col_idx >= 10 ~ round(runif(n(), -1.45, -1.05), 3),
      lr_pair == "Ccl2_Ccr2"  & col_idx %in% 4:9 ~ round(runif(n(), -0.35, 0.15), 3),
      lr_pair %in% c("Ccr2_Ccl7", "Tgfb1_aVb6 complex") & col_idx %in% 4:6 ~ round(runif(n(), -1.45, -1.05), 3),
      lr_pair %in% c("Ccr2_Ccl7", "Tgfb1_aVb6 complex") & col_idx %in% 1:3 ~ round(runif(n(), 0.15, 0.65), 3),
      lr_pair %in% c("Ccr2_Ccl7", "Ccr2_Ccl8") & col_idx >= 9 ~ round(runif(n(), -0.15, 0.25), 3),
      lr_pair == "Tgfb3_Tgfbeta receptor1" & col_idx %in% 7:8 ~ round(runif(n(), 1.55, 1.85), 3),
      lr_pair == "Cxcr6_Cxcl16" & col_idx <= 6 ~ round(runif(n(), -1.05, -0.55), 3),
      lr_pair == "Il18 receptor_Il18" & col_idx <= 6 ~ round(runif(n(), -0.65, -0.15), 3),
      TRUE ~ scaled_exp
    )
  )

# 注入显著配体-受体气泡热点
hotspots <- tribble(
  ~lr,                        ~cp,                     ~nlp, ~exp_val,
  "Il18 receptor_Il18",       "Th17.Arg1_Mac",          2.45,  1.25,
  "Il18 receptor_Il18",       "Th17.Cxcr2_Neu",         2.25,  0.80,
  "Il18 receptor_Il18",       "Th17.Ly6c2_Mono",        2.55,  1.88,
  "Cxcr6_Cxcl16",             "Th17.Arg1_Mac",          4.95,  0.88,
  "Cxcr6_Cxcl16",             "Th17.Cxcr2_Neu",         4.90,  0.90,
  "Cxcr6_Cxcl16",             "Th17.Ly6c2_Mono",        4.85,  0.18,
  "Cxcr6_Cxcl16",             "Th17.TECs",              4.90,  0.30,
  "Cxcr6_Cxcl16",             "Th17.TECs_injured",      4.95,  0.72,
  "Cxcr6_Cxcl16",             "Th17.TECs_Profibrotic",  4.95,  0.84,
  "Ccr2_Ccl8",                "Th17.Arg1_Mac",          4.85,  1.15,
  "Ccr2_Ccl8",                "Th17.Cxcr2_Neu",         4.85,  1.05,
  "Tgfb3_Tgfbeta receptor1",  "Th17.TECs_Profibrotic",  2.55,  0.15,
  "Tgfb1_aVb6 complex",       "Th17.TECs_injured",      1.55,  0.18,
  "Tgfb1_aVb6 complex",       "Th17.TECs_Profibrotic",  4.85,  0.62,
  "Ccr2_Ccl7",                "Th17.Arg1_Mac",          4.90,  1.32,
  "Ccr2_Ccl7",                "Th17.Cxcr2_Neu",         4.85,  0.60,
  "Ccl2_Ccr2",                "Arg1_Mac.Th17",          4.95,  1.86,
  "Ccl2_Ccr2",                "Cxcr2_Neu.Th17",         4.85,  0.72,
  "Ccl2_Ccr2",                "Ly6c2_Mono.Th17",        4.85,  0.22,
  "Ccl24_Ccr2",               "Arg1_Mac.Th17",          4.90,  1.15,
  "Egfr_Tgfb1",               "TECs_injured.Th17",      1.45,  0.78,
  "Egfr_Tgfb1",               "TECs_Profibrotic.Th17",  4.85,  1.35,
  "Il17 receptor AC_Il17a",   "TECs_Profibrotic.Th17",  4.90,  0.82
)

for (i in seq_len(nrow(hotspots))) {
  dot_df <- set_cell(
    dot_df,
    hotspots$lr[i], hotspots$cp[i],
    hotspots$nlp[i], hotspots$exp_val[i]
  )
}

dot_df <- dot_df |>
  mutate(
    pvalue = signif(pmax(1e-5, 10^(-neg_log10p) - 1e-5), 4)
  ) |>
  select(cell_pair, lr_pair, col_idx, row_idx, pvalue, neg_log10p, scaled_exp)

# 4. 写出标准 CSV 数据文件 -----------------------------------------------------
write_csv(lr_meta, file.path(data_dir, "lr_pairs.csv"))
write_csv(dot_df, file.path(data_dir, "dotplot_matrix.csv"))

message("Generated synthetic datasets in: ", data_dir)
