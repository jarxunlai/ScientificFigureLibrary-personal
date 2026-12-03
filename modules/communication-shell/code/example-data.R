# 模块：communication-shell 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "communication-shell-data")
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
  library(readr)
})

# 2. 固定随机种子与节点元信息 -------------------------------------------------
set.seed(20261203)

# 11 个细胞亚群按顺/逆时针圆周排布（30° 均匀格点，与贝壳图参考几何一致）
nodes_df <- tibble(
  cell_type  = c("Epi", "CD4+T", "CD8+T", "NK", "NKT", "BC", "Plasma", "DC", "Mac", "Endo", "Fib"),
  angle_deg  = c(-15, 15, 45, 75, 105, 135, 165, 195, 225, 255, 285),
  node_hex   = c(
    "#139B72", "#E41A1C", "#2B7BBA", "#4DAF4A", "#984EA3",
    "#F29400", "#D6608D", "#9B7EC6", "#A65628", "#4DBBD5", "#253470"
  ),
  group_size = c(960, 260, 680, 120, 120, 200, 150, 180, 560, 120, 170)
)

# 3. 构造 4 个配对情境下的合成单向传出通讯强度数据 ----------------------------
# 展示同一发送亚群在不同微环境状态（NT/PT 或 PT/MT）中的外发信号强度变化
panels_meta <- tibble(
  panel_id    = c("epi_nt", "epi_pt", "fib_pt", "fib_mt"),
  panel_tag   = c("C", "", "F", ""),
  sender      = c("Epi", "Epi", "Fib", "Fib"),
  condition   = c("NT", "PT", "PT", "MT"),
  panel_title = c(
    "Interaction strength from Epi in NT",
    "Interaction strength from Epi in PT",
    "Interaction strength from Fib in PT",
    "Interaction strength from Fib in MT"
  ),
  col_slot    = c(1L, 1L, 2L, 2L),
  row_slot    = c(1L, 2L, 1L, 2L)
)

# 独立生成的合成强度（添加轻微固定种子扰动后保留一位小数，呈现清晰梯度）
jitter_round <- function(x, sd = 0.025) {
  out <- round(pmax(0.05, pmin(1.0, x + rnorm(length(x), 0, sd))), 1)
  out
}

edges_df <- bind_rows(
  # Epi -> NT (稀疏且较弱)
  tibble(
    panel_id = "epi_nt", sender = "Epi",
    target   = c("BC", "DC", "Mac"),
    strength = c(0.2, 0.2, 0.1)
  ),
  # Epi -> PT (显著增强并扩展至多个免疫亚群，伴微弱自分泌环)
  tibble(
    panel_id = "epi_pt", sender = "Epi",
    target   = c("BC", "NKT", "NK", "CD8+T", "CD4+T", "Plasma", "DC", "Mac", "Epi"),
    strength = c(0.3, 0.2, 0.2, 0.2, 0.3, 0.1, 0.3, 0.2, 0.05)
  ),
  # Fib -> PT (中等强度扇形辐射，含自分泌环)
  tibble(
    panel_id = "fib_pt", sender = "Fib",
    target   = c("Plasma", "BC", "NKT", "NK", "CD8+T", "CD4+T", "Epi", "DC", "Mac", "Fib"),
    strength = jitter_round(c(0.20, 0.40, 0.41, 0.39, 0.42, 0.59, 0.11, 0.51, 0.49, 0.30))
  ),
  # Fib -> MT (转移灶中全面增强的高强度贝壳扇面)
  tibble(
    panel_id = "fib_mt", sender = "Fib",
    target   = c("Plasma", "BC", "NKT", "NK", "CD8+T", "CD4+T", "Epi", "DC", "Mac", "Endo", "Fib"),
    strength = jitter_round(c(0.41, 0.39, 0.81, 0.79, 0.89, 0.80, 0.90, 0.70, 0.99, 0.21, 0.70))
  )
)

# 4. 写出 CSV 文件 ------------------------------------------------------------
write_csv(nodes_df, file.path(data_dir, "nodes.csv"))
write_csv(panels_meta, file.path(data_dir, "panels.csv"))
write_csv(edges_df, file.path(data_dir, "edges.csv"))

message("Generated synthetic datasets in: ", data_dir)
