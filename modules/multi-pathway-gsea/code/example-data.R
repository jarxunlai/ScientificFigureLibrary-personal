# 模块：multi-pathway-gsea 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "multi-pathway-gsea-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# ==============================================================================
# 01-multi-pathway-gsea: 生成多通路 GSEA 富集曲线与基因排序条形码的合成示例数据
# ==============================================================================
# 说明：
# - 本脚本使用固定随机种子独立生成合成排序基因统计量与 4 条通路的基因命中位置，
#   并按标准加权 GSEA 算法（Subramanian et al., 2005; p = 1）计算真实一致的
#   running enrichment score 曲线、置换 NES 与 P 值。
# - 所有数据均为用于绘图层复刻演示的合成示例，不代表任何真实临床或实验结果。

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# 1. 解析脚本目录与输出路径 ----------------------------------------------------
resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(),
                winslash = "/", mustWork = FALSE)
}

script_dir <- resolve_script_dir()
data_dir <- .override_data_dir
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# 2. 定义加权 GSEA 计算与置换检验函数 ------------------------------------------
calc_gsea_curve <- function(hit_ranks, metric_abs, n_total) {
  is_hit <- logical(n_total)
  is_hit[hit_ranks] <- TRUE
  n_hit <- sum(is_hit)
  n_miss <- n_total - n_hit

  hit_weights <- metric_abs[is_hit]
  step_hit <- numeric(n_total)
  step_hit[is_hit] <- hit_weights / sum(hit_weights)

  step_miss <- numeric(n_total)
  step_miss[!is_hit] <- -1 / n_miss

  running_es <- cumsum(step_hit + step_miss)
  max_es <- max(running_es)
  min_es <- min(running_es)
  es <- if (abs(max_es) >= abs(min_es)) max_es else min_es

  list(running_es = running_es, es = es)
}

calc_gsea_perm <- function(hit_ranks, metric_abs, n_total, obs_es, n_perm = 1000L) {
  n_hit <- length(hit_ranks)
  n_miss <- n_total - n_hit
  miss_step <- -1 / n_miss

  perm_es <- numeric(n_perm)
  for (b in seq_len(n_perm)) {
    h <- sample.int(n_total, n_hit, replace = FALSE)
    w <- metric_abs[h]
    steps <- rep(miss_step, n_total)
    steps[h] <- w / sum(w)
    rs <- cumsum(steps)
    mx <- max(rs)
    mn <- min(rs)
    perm_es[b] <- if (abs(mx) >= abs(mn)) mx else mn
  }

  if (obs_es >= 0) {
    pos_null <- perm_es[perm_es > 0]
    nes <- obs_es / mean(pos_null)
    pval <- (sum(perm_es >= obs_es) + 1) / (n_perm + 1)
  } else {
    neg_null <- perm_es[perm_es < 0]
    nes <- obs_es / abs(mean(neg_null))
    pval <- (sum(perm_es <= obs_es) + 1) / (n_perm + 1)
  }

  list(nes = nes, pval = pval)
}

sample_unique_ranks <- function(n_genes, n_total, probs) {
  probs <- pmax(probs, 1e-8)
  probs <- probs / sum(probs)
  sort(sample.int(n_total, size = n_genes, replace = FALSE, prob = probs))
}

# 3. 构造合成基因排序统计量与 4 条通路命中位置 ---------------------------------
set.seed(20261203)

n_total <- 7800L
ranks_all <- seq_len(n_total)
u <- (ranks_all - 0.5) / n_total

# 对称递减的排序基因权重（两端略重，贴合常见差异表达排序统计量分布）
ranked_metric <- sort(rnorm(n_total, mean = 0, sd = 1.45), decreasing = TRUE)
metric_abs <- abs(ranked_metric) + 0.15

# 设计 4 条通路的合成命中概率分布，分别呈现强正向、中正向与负向富集形态
prob_mtorc1 <- 0.60 * dbeta(u, 1.05, 3.5) + 0.27 * dunif(u) + 0.13 * dbeta(u, 12, 1.8)
prob_g2m    <- 0.92 * dbeta(u, 0.80, 5.8) + 0.08 * dbeta(u, 1.4, 2.4)
prob_tnf    <- 0.16 * dbeta(u, 1.6, 10.5) + 0.24 * dunif(u) + 0.60 * dbeta(u, 3.3, 1.15)
prob_cycle  <- 0.78 * dbeta(u, 0.88, 4.4) + 0.14 * dbeta(u, 2.2, 2.6) + 0.08 * dbeta(u, 18, 1.2)

pathway_specs <- tibble(
  pathway = c(
    "mTORC1 signalling",
    "G2M checkpoint",
    "TNF signalling through NF-kB",
    "Cell cycle"
  ),
  pathway_label = c(
    "mTORC1 signalling",
    "G2M checkpoint",
    "TNF signalling\nthrough NF-\u03baB",
    "Cell cycle"
  ),
  color = c("#009E73", "#2BB3E8", "#F09B00", "#000000"),
  n_genes = c(154L, 138L, 124L, 84L),
  display_order = 1:4
)

hit_prob_list <- list(
  "mTORC1 signalling"            = prob_mtorc1,
  "G2M checkpoint"               = prob_g2m,
  "TNF signalling through NF-kB" = prob_tnf,
  "Cell cycle"                   = prob_cycle
)

# 4. 计算各通路富集曲线、命中位点与置换统计量 ----------------------------------
curves_list <- vector("list", nrow(pathway_specs))
hits_list   <- vector("list", nrow(pathway_specs))
summary_rows <- vector("list", nrow(pathway_specs))

for (i in seq_len(nrow(pathway_specs))) {
  pw <- pathway_specs$pathway[i]
  ng <- pathway_specs$n_genes[i]
  hits <- sample_unique_ranks(ng, n_total, hit_prob_list[[pw]])

  res_curve <- calc_gsea_curve(hits, metric_abs, n_total)
  res_perm  <- calc_gsea_perm(hits, metric_abs, n_total, res_curve$es, n_perm = 1000L)

  # 保留全部命中位置、起终点及每 5 个排序位点，保证曲线折点精准且文件轻量
  keep_idx <- sort(unique(c(1L, n_total, seq(1L, n_total, by = 5L), hits, pmax(1L, hits - 1L))))

  curves_list[[i]] <- tibble(
    pathway = pw,
    rank = c(0L, keep_idx),
    running_es = c(0, res_curve$running_es[keep_idx])
  )

  hits_list[[i]] <- tibble(
    pathway = pw,
    rank = hits
  )

  p_formatted <- if (res_perm$pval < 0.001) {
    "< 0.001"
  } else {
    sprintf("%.3f", res_perm$pval)
  }

  summary_rows[[i]] <- pathway_specs[i, ] %>%
    mutate(
      es = round(res_curve$es, 4),
      nes = round(res_perm$nes, 3),
      p_value = round(res_perm$pval, 4),
      p_label = p_formatted,
      n_total_genes = n_total
    )
}

curves_df  <- bind_rows(curves_list)
hits_df    <- bind_rows(hits_list)
summary_df <- bind_rows(summary_rows)

# 5. 写出 CSV 文件 -------------------------------------------------------------
write_csv(curves_df,  file.path(data_dir, "gsea_curves.csv"))
write_csv(hits_df,    file.path(data_dir, "gsea_hits.csv"))
write_csv(summary_df, file.path(data_dir, "gsea_summary.csv"))

cat("Generated synthetic GSEA data in:", data_dir, "\n")
print(summary_df %>% select(pathway, es, nes, p_label, n_genes))
