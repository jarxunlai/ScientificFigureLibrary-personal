# 模块：clinical-oncoprint 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "clinical-oncoprint-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 1. 路径解析与固定随机种子 --------------------------------------------------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) >= 1L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = TRUE)))
  }
  normalizePath(getwd(), mustWork = TRUE)
}

script_dir <- get_script_dir()
project_dir <- if (basename(script_dir) == "code") dirname(script_dir) else script_dir
data_dir <- .override_data_dir
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20250319)

# 2. 定义通路分组基因与合成样本队列 --------------------------------------------
# 所有样本、临床/免疫组化指标、变异记录与 TMB 均为独立生成的合成示例数据。
pathway_genes <- list(
  "DNA Repair Pathway" = c("ATM", "TP53", "BRCA2", "RAD50", "BRCA1", "MUTYH", "NSD2"),
  "Histone/Chromatin Modification" = c("KMT2D", "SMARCA4", "SP140", "ARID1A", "KMT2C", "KMT2B"),
  "Cell Cycle" = c("CCND1", "SYNE1", "PCNT", "DYNC1I1", "PCLO"),
  "Ubiquitin Protein Transferase" = c("UBR5"),
  "NF-kappaB" = c("CARD11", "NFKBIE"),
  "PI3K-AKT signaling pathway" = c("TSC2", "ERBB2"),
  "Other" = c(
    "S1PR1", "DNAH5", "KIAA1671", "ANK2", "APC", "CHD2", "LRP2", "MEFV",
    "PLCB1", "SAMHD1", "TET2", "ZFHX4", "CHD7", "EWSR1", "FAT4", "GNAS"
  ),
  "NOTCH Signaling Pathway" = c("SPEN", "EP300", "NCOR1", "NOTCH1", "NOTCH2"),
  "Apoptosis" = c("BIRC3", "SPTAN1")
)

genes <- data.frame(
  gene = unname(unlist(pathway_genes)),
  pathway = rep(names(pathway_genes), lengths(pathway_genes)),
  pathway_order = rep(seq_along(pathway_genes), lengths(pathway_genes)),
  stringsAsFactors = FALSE
)

n_samples <- 120L
sample_ids <- sprintf("S%03d", seq_len(n_samples))

# 3. 生成通路基因变异矩阵（含单次命中、同型多命中与异型双命中） -----------------
variant_types <- c(
  "Missense Mutation",
  "Frame Shift Ins",
  "Frame Shift Del",
  "In Frame Del",
  "Nonsense Mutation",
  "In Frame Ins",
  "Splice Site"
)
variant_prob <- c(0.60, 0.05, 0.09, 0.03, 0.12, 0.03, 0.08)

# 与参考图结构接近的基线基因突变频率（同通路内由高到低）
gene_freq <- c(
  # DNA Repair Pathway
  0.42, 0.14, 0.08, 0.07, 0.04, 0.03, 0.03,
  # Histone/Chromatin Modification
  0.22, 0.13, 0.10, 0.09, 0.08, 0.05,
  # Cell Cycle
  0.12, 0.07, 0.06, 0.05, 0.05,
  # Ubiquitin Protein Transferase
  0.11,
  # NF-kappaB
  0.08, 0.04,
  # PI3K-AKT signaling pathway
  0.08, 0.04,
  # Other
  0.07, 0.06, 0.06, 0.05, 0.05, 0.05, 0.05, 0.05,
  0.05, 0.05, 0.05, 0.05, 0.04, 0.04, 0.04, 0.04,
  # NOTCH Signaling Pathway
  0.07, 0.04, 0.04, 0.04, 0.04,
  # Apoptosis
  0.06, 0.04
)
stopifnot(length(gene_freq) == nrow(genes))

# 保留 4 个无面板变异样本，其余样本按轻度异质负荷抽样
unaltered_idx <- tail(seq_len(n_samples), 4L)
sample_weight <- rep(1, n_samples)
sample_weight[-unaltered_idx] <- rgamma(n_samples - length(unaltered_idx), shape = 5, rate = 5)
sample_weight[unaltered_idx] <- 0

hit_list <- vector("list", nrow(genes))
for (g in seq_len(nrow(genes))) {
  probs <- pmin(0.85, gene_freq[g] * sample_weight)
  altered <- which(runif(n_samples) < probs)
  if (length(altered) == 0L) {
    altered <- sample(setdiff(seq_len(n_samples), unaltered_idx), 3L)
  }
  v1 <- sample(variant_types, length(altered), replace = TRUE, prob = variant_prob)
  df_g <- data.frame(
    sample = sample_ids[altered],
    gene = genes$gene[g],
    variant = v1,
    stringsAsFactors = FALSE
  )

  # 在高频基因与部分细胞中添加第二次命中，演示 Multi Hit 与异型叠加矩形
  multi_rate <- if (gene_freq[g] >= 0.12) 0.24 else 0.10
  multi_sel <- which(runif(length(altered)) < multi_rate)
  if (length(multi_sel) > 0L) {
    v2 <- vapply(v1[multi_sel], function(first_v) {
      if (runif(1L) < 0.42) {
        first_v
      } else {
        sample(variant_types[variant_types != first_v], 1L,
               prob = variant_prob[variant_types != first_v])
      }
    }, character(1))
    df_multi <- data.frame(
      sample = sample_ids[altered[multi_sel]],
      gene = genes$gene[g],
      variant = v2,
      stringsAsFactors = FALSE
    )
    df_g <- rbind(df_g, df_multi)
  }
  hit_list[[g]] <- df_g
}

variants <- do.call(rbind, hit_list)

# 确保非未突变队列中的每个样本至少携带 1 个面板变异，使总体受累率贴近参考图 (~96.7%)
active_samples <- sample_ids[-unaltered_idx]
missing_active <- setdiff(active_samples, unique(variants$sample))
if (length(missing_active) > 0L) {
  fallback_genes <- sample(genes$gene, length(missing_active), replace = TRUE, prob = gene_freq)
  fallback_vars <- sample(variant_types, length(missing_active), replace = TRUE, prob = variant_prob)
  variants <- rbind(
    variants,
    data.frame(
      sample = missing_active,
      gene = fallback_genes,
      variant = fallback_vars,
      stringsAsFactors = FALSE
    )
  )
}

variants <- variants[order(variants$sample, match(variants$gene, genes$gene)), ]
rownames(variants) <- NULL

# 4. 生成样本级全外显子 TMB 分类计数与 8 条临床/IHC 注释轨 ----------------------
tmb_base <- round(rgamma(n_samples, shape = 4.2, scale = 20) + 18)
tmb_base[unaltered_idx] <- round(runif(length(unaltered_idx), 12, 35))
# 制造 1 个高突变负荷离群样本（接近参考图顶部尖峰）
hyper_idx <- 14L
tmb_base[hyper_idx] <- 548L

tmb_prob <- c(0.76, 0.02, 0.04, 0.02, 0.09, 0.01, 0.06)
tmb_rows <- lapply(seq_len(n_samples), function(i) {
  counts <- as.integer(rmultinom(1L, size = tmb_base[i], prob = tmb_prob))
  data.frame(
    sample = sample_ids[i],
    variant = variant_types,
    count = counts,
    stringsAsFactors = FALSE
  )
})
tmb <- do.call(rbind, tmb_rows)
tmb <- tmb[tmb$count > 0L, ]
rownames(tmb) <- NULL

# 与部分突变保持温和合成关联，让底部临床色带呈现自然的视觉结构
tp53_mut <- sample_ids %in% variants$sample[variants$gene == "TP53"]
atm_mut <- sample_ids %in% variants$sample[variants$gene == "ATM"]

samples <- data.frame(
  sample = sample_ids,
  biopsy_type = sample(c("FF", "FFPE"), n_samples, TRUE, c(0.32, 0.68)),
  sox11_ihc = sample(c("Positive", "Negative", "N/A"), n_samples, TRUE, c(0.62, 0.24, 0.14)),
  tp53_ihc = ifelse(
    tp53_mut,
    sample(c("Positive", "Negative", "N/A"), n_samples, TRUE, c(0.62, 0.26, 0.12)),
    sample(c("Positive", "Negative", "N/A"), n_samples, TRUE, c(0.18, 0.68, 0.14))
  ),
  ki67_counts = sample(c("Positive", "Negative", "N/A"), n_samples, TRUE, c(0.42, 0.45, 0.13)),
  primary_regimen = sample(c("Yes", "No", "N/A"), n_samples, TRUE, c(0.74, 0.18, 0.08)),
  age = ifelse(
    atm_mut,
    sample(c("<60", ">=60", "N/A"), n_samples, TRUE, c(0.36, 0.58, 0.06)),
    sample(c("<60", ">=60", "N/A"), n_samples, TRUE, c(0.28, 0.65, 0.07))
  ),
  clinical_stage = sample(c("Early", "Late", "N/A"), n_samples, TRUE, c(0.24, 0.68, 0.08)),
  biological_sex = sample(c("Female", "Male", "N/A"), n_samples, TRUE, c(0.27, 0.68, 0.05)),
  stringsAsFactors = FALSE
)

# 5. 写出四个独立输入 CSV ------------------------------------------------------
write.csv(genes, file.path(data_dir, "genes.csv"), row.names = FALSE)
write.csv(samples, file.path(data_dir, "samples.csv"), row.names = FALSE)
write.csv(variants, file.path(data_dir, "variants.csv"), row.names = FALSE)
write.csv(tmb, file.path(data_dir, "tmb.csv"), row.names = FALSE)
