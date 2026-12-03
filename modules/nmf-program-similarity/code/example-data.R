# 模块：nmf-program-similarity 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "nmf-program-similarity-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# ==============================================================================
# 02-nmf-program-similarity: 生成 NMF 转录程序 Jaccard 相似性矩阵的合成示例数据
# ==============================================================================
# 说明：
# - 本脚本使用固定随机种子构造 300 个合成 NMF 转录程序（按 37 个元程序 MP1–MP37
#   和 11 个功能超类分组），为每个程序从结构化合成基因池抽样 50 个基因，通过真实
#   集合交并比计算对称 Jaccard 相似性矩阵（百分比标度 0–25+）。
# - 与 Gavish et al. (Nature 2023) 的真实 3,163 个肿瘤程序不同，本数据为等比例
#   缩放的纯合成示例（n = 300），仅用于复刻热图结构、嵌套框线与注释目录版式。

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

# 2. 定义 37 个元程序（MP1–MP37）与 11 个功能超类的合成规模配置 ----------------
set.seed(20261203)

mp_specs <- tribble(
  ~mp_id, ~mp_name,                     ~group_id, ~group_name,           ~sublineage, ~n_prog, ~coh_hi, ~coh_lo,
  "MP1",  "G2/M",                        1L,        "Cell cycle",          NA_character_, 64L, 0.88, 0.34,
  "MP2",  "G1/S",                        1L,        "Cell cycle",          NA_character_, 30L, 0.90, 0.42,
  "MP3",  "HMG rich",                    1L,        "Cell cycle",          NA_character_,  5L, 0.78, 0.46,
  "MP4",  "Chromatin",                   1L,        "Cell cycle",          NA_character_,  5L, 0.76, 0.44,
  "MP5",  "Stress",                      2L,        "Stress or hypoxia",   NA_character_, 30L, 0.86, 0.36,
  "MP6",  "Hypoxia",                     2L,        "Stress or hypoxia",   NA_character_, 13L, 0.82, 0.40,
  "MP7",  "Stress (in vitro)",           2L,        "Stress or hypoxia",   NA_character_,  9L, 0.78, 0.42,
  "MP8",  "Proteasomal deg.",            3L,        "Protein reg.",        NA_character_, 18L, 0.85, 0.40,
  "MP9",  "Unfolded prot. response",     3L,        "Protein reg.",        NA_character_,  4L, 0.80, 0.48,
  "MP10", "Protein maturation",          3L,        "Protein reg.",        NA_character_,  3L, 0.78, 0.48,
  "MP11", "Translation init.",           3L,        "Protein reg.",        NA_character_,  3L, 0.78, 0.48,
  "MP12", "EMT I",                       4L,        "Mesenchymal",         NA_character_,  6L, 0.82, 0.44,
  "MP13", "EMT II",                      4L,        "Mesenchymal",         NA_character_,  6L, 0.80, 0.44,
  "MP14", "EMT III",                     4L,        "Mesenchymal",         NA_character_,  5L, 0.78, 0.44,
  "MP15", "EMT IV",                      4L,        "Mesenchymal",         NA_character_,  3L, 0.78, 0.48,
  "MP16", "MES (glioma)",                4L,        "Mesenchymal",         NA_character_,  3L, 0.78, 0.48,
  "MP17", "Interferon and MHC II (I)",   5L,        "Interferon and MHC II", NA_character_, 9L, 0.84, 0.44,
  "MP18", "Interferon and MHC II (II)",  5L,        "Interferon and MHC II", NA_character_, 5L, 0.80, 0.46,
  "MP19", "EpiSen",                      6L,        "Senescence",          NA_character_, 12L, 0.84, 0.42,
  "MP20", "MYC",                         7L,        "Oncogenic",           NA_character_,  9L, 0.82, 0.44,
  "MP21", "Respiration",                 8L,        "Respiration",         NA_character_,  8L, 0.84, 0.46,
  "MP22", "Secreted I",                  9L,        "Secreted",            NA_character_,  4L, 0.80, 0.48,
  "MP23", "Secreted II",                 9L,        "Secreted",            NA_character_,  3L, 0.78, 0.48,
  "MP24", "Cilia",                      10L,        "Cilia",               NA_character_,  5L, 0.85, 0.50,
  "MP25", "Astrocytes",                 11L,        "Lineage related",     "Neural",       4L, 0.82, 0.48,
  "MP26", "NPC (glioma)",               11L,        "Lineage related",     "Neural",       3L, 0.80, 0.48,
  "MP27", "Oligo. progenitor",          11L,        "Lineage related",     "Neural",       3L, 0.80, 0.48,
  "MP28", "Oligo. normal",              11L,        "Lineage related",     "Neural",       3L, 0.80, 0.48,
  "MP29", "NPC and OPC",                11L,        "Lineage related",     "Neural",       2L, 0.80, 0.54,
  "MP30", "PDAC classical",             11L,        "Lineage related",     "Other",        4L, 0.82, 0.48,
  "MP31", "Alveolar",                   11L,        "Lineage related",     "Other",        3L, 0.80, 0.48,
  "MP32", "Skin pigmentation",          11L,        "Lineage related",     "Other",        3L, 0.80, 0.48,
  "MP33", "RBCs",                       11L,        "Lineage related",     "Haemat.",      3L, 0.82, 0.50,
  "MP34", "Platelet activation",        11L,        "Lineage related",     "Haemat.",      3L, 0.80, 0.48,
  "MP35", "Haemato. related I",         11L,        "Lineage related",     "Haemat.",      3L, 0.80, 0.48,
  "MP36", "Immunoglobulins",            11L,        "Lineage related",     "Haemat.",      2L, 0.82, 0.54,
  "MP37", "Haemato. related II",        11L,        "Lineage related",     "Haemat.",      2L, 0.78, 0.52
)

n_total_prog <- sum(mp_specs$n_prog)
stopifnot(n_total_prog == 300L)

# 3. 为每个合成程序抽样 50 个基因并计算真实对称 Jaccard 相似性矩阵 ----------
n_genes_per_prog <- 50L
n_mp <- nrow(mp_specs)

# 构造分层基因宇宙（大幅扩充背景噪声基因库以保持非相关区洁净白底）
mp_pool_size   <- 80L
grp_pool_size  <- 55L
bg_streak_size <- 50L
noise_size     <- 15000L

offset_mp     <- 0L
offset_grp    <- n_mp * mp_pool_size
offset_streak <- offset_grp + 11L * grp_pool_size
offset_noise  <- offset_streak + bg_streak_size
n_universe    <- offset_noise + noise_size

prog_gene_mat <- matrix(0, nrow = n_total_prog, ncol = n_universe)
prog_meta_list <- vector("list", n_mp)

# 同超类相邻 MP 间的基因共享权重（细胞周期 MP1–2 略高，其余超类柔和过渡）
group_cross_max <- c(
  `1` = 9L, `2` = 6L, `3` = 5L, `4` = 5L, `5` = 5L,
  `6` = 3L, `7` = 3L, `8` = 2L, `9` = 4L, `10` = 2L, `11` = 4L
)

row_cursor <- 1L
for (k in seq_len(n_mp)) {
  spec <- mp_specs[k, ]
  np   <- spec$n_prog
  g_id <- spec$group_id

  mp_genes <- (offset_mp + (k - 1L) * mp_pool_size + 1L):(offset_mp + k * mp_pool_size)
  mp_probs <- exp(-seq(0, 2.8, length.out = mp_pool_size))
  mp_probs <- mp_probs / sum(mp_probs)

  grp_genes <- (offset_grp + (g_id - 1L) * grp_pool_size + 1L):(offset_grp + g_id * grp_pool_size)
  grp_probs <- exp(-seq(0, 1.9, length.out = grp_pool_size))
  grp_probs <- grp_probs / sum(grp_probs)

  streak_genes <- (offset_streak + 1L):(offset_streak + bg_streak_size)
  noise_genes  <- (offset_noise + 1L):(offset_noise + noise_size)

  # 类内平滑递减聚合度 + 适度个体波动，使每个对角块自然形成从深紫到浅杏的条纹渐变
  base_strength <- seq(spec$coh_hi, spec$coh_lo, length.out = np) + rnorm(np, 0, 0.055)
  base_strength <- pmin(pmax(base_strength, 0.28), 0.94)

  # 极少数程序携带微弱跨集群通用条纹基因（形成细腻浅色背景条纹而非随机斑点）
  has_streak <- rbinom(np, 1, prob = if (g_id %in% c(1L, 2L, 3L)) 0.14 else 0.06)

  for (j in seq_len(np)) {
    n_core <- max(11L, min(38L, as.integer(round(41 * base_strength[j]))))
    g_cap  <- group_cross_max[as.character(g_id)]
    # 细胞周期 MP1 与 MP2 之间保持适中共享，呈现柔和粉杏交叉块与条纹
    n_grp  <- if (k %in% c(1L, 2L)) {
      as.integer(round(runif(1, 5, 11)))
    } else {
      as.integer(round(runif(1, 1, g_cap)))
    }
    n_grp <- min(n_grp, max(1L, n_genes_per_prog - n_core - 2L))
    n_str <- if (has_streak[j] == 1L) min(4L, n_genes_per_prog - n_core - n_grp) else 0L
    n_noi <- n_genes_per_prog - n_core - n_grp - n_str

    chosen <- c(
      sample(mp_genes, size = n_core, replace = FALSE, prob = mp_probs),
      sample(grp_genes, size = n_grp, replace = FALSE, prob = grp_probs),
      if (n_str > 0L) sample(streak_genes, size = n_str, replace = FALSE) else integer(0),
      if (n_noi > 0L) sample(noise_genes, size = n_noi, replace = FALSE) else integer(0)
    )
    prog_gene_mat[row_cursor, chosen] <- 1
    row_cursor <- row_cursor + 1L
  }

  prog_meta_list[[k]] <- tibble(
    mp_id = spec$mp_id,
    mp_name = spec$mp_name,
    group_id = g_id,
    group_name = spec$group_name,
    sublineage = spec$sublineage
  ) %>% slice(rep(1L, np))
}

prog_meta <- bind_rows(prog_meta_list)

# 计算真实对称 Jaccard 相似性（百分比 0–100）
inter_mat <- tcrossprod(prog_gene_mat)
union_mat <- (2 * n_genes_per_prog) - inter_mat
jaccard_mat <- 100 * inter_mat / union_mat
diag(jaccard_mat) <- 25

# 在每个 MP 内部按类内平均 Jaccard 相似性降序排序，自然呈现左上深紫至右下浅杏梯度
reorder_idx <- integer(n_total_prog)
cursor <- 1L
for (k in seq_len(n_mp)) {
  np <- mp_specs$n_prog[k]
  idx_block <- cursor:(cursor + np - 1L)
  if (np > 1L) {
    sub_mat <- jaccard_mat[idx_block, idx_block, drop = FALSE]
    diag(sub_mat) <- NA
    mean_sim <- rowMeans(sub_mat, na.rm = TRUE)
    ord <- order(mean_sim, decreasing = TRUE)
    reorder_idx[idx_block] <- idx_block[ord]
  } else {
    reorder_idx[idx_block] <- idx_block
  }
  cursor <- cursor + np
}

jaccard_mat <- jaccard_mat[reorder_idx, reorder_idx]
prog_meta <- prog_meta[reorder_idx, ] %>%
  mutate(
    program_idx = row_number(),
    program_id = sprintf("P%03d", program_idx)
  ) %>%
  select(program_id, program_idx, mp_id, mp_name, group_id, group_name, sublineage)

# 4. 汇总 MP、超类与 Lineage 子类块边界表 --------------------------------------
mp_blocks <- prog_meta %>%
  group_by(mp_id, mp_name, group_id, group_name, sublineage) %>%
  summarise(
    start_idx = min(program_idx),
    end_idx = max(program_idx),
    n_programs = n(),
    .groups = "drop"
  ) %>%
  arrange(start_idx)

group_labels_tbl <- tribble(
  ~group_id, ~group_label,            ~mp_range_label,
  1L,        "Cell cycle",            "(MP1\u20134)",
  2L,        "Stress or hypoxia",     "(MP5\u20137)",
  3L,        "Protein reg.",          "(MP8\u201311)",
  4L,        "Mesenchymal",           "(MP12\u201316)",
  5L,        "Interferon and MHC II", "(MP17 and MP18)",
  6L,        "Senescence",            "(MP19)",
  7L,        "Oncogenic",             "(MP20)",
  8L,        "Respiration",           "(MP21)",
  9L,        "Secreted",              "(MP22 and MP23)",
  10L,       "Cilia",                 "(MP24)",
  11L,       "Lineage related",       "(Neural MP25\u201329)\n(Other MP30\u201332)\n(Haemat. MP33\u201337)"
)

group_blocks <- prog_meta %>%
  group_by(group_id) %>%
  summarise(
    start_idx = min(program_idx),
    end_idx = max(program_idx),
    n_programs = n(),
    .groups = "drop"
  ) %>%
  left_join(group_labels_tbl, by = "group_id") %>%
  arrange(group_id)

sublineage_blocks <- prog_meta %>%
  filter(!is.na(sublineage)) %>%
  group_by(sublineage) %>%
  summarise(
    start_idx = min(program_idx),
    end_idx = max(program_idx),
    .groups = "drop"
  ) %>%
  arrange(start_idx)

# 5. 生成右侧三栏 MP 功能注释目录表 --------------------------------------------
mp_annotations <- tribble(
  ~col_id, ~row_order, ~entry_type,  ~text,
  # 第 1 栏
  1L,  1, "category",   "Cell cycle",
  1L,  2, "mp",         "MP1 G2/M",
  1L,  3, "mp",         "MP2 G1/S",
  1L,  4, "mp",         "MP3 HMG rich",
  1L,  5, "mp",         "MP4 Chromatin",
  1L,  7, "category",   "Stress or hypoxia",
  1L,  8, "mp",         "MP5 Stress",
  1L,  9, "mp",         "MP6 Hypoxia",
  1L, 10, "mp",         "MP7 Stress (in vitro)",
  1L, 12, "category",   "Protein reg.",
  1L, 13, "mp",         "MP8 Proteasomal deg.",
  1L, 14, "mp",         "MP9 Unfolded prot. response",
  1L, 15, "mp",         "MP10 Protein maturation",
  1L, 16, "mp",         "MP11 Translation init.",
  1L, 18, "category",   "Mesenchymal",
  1L, 19, "mp",         "MP12 EMT I",
  1L, 20, "mp",         "MP13 EMT II",
  1L, 21, "mp",         "MP14 EMT III",
  1L, 22, "mp",         "MP15 EMT IV",
  1L, 23, "mp",         "MP16 MES (glioma)",
  1L, 25, "category",   "Interferon and MHC II",
  1L, 26, "mp",         "MP17 Interferon and MHC II (I)",
  1L, 27, "mp",         "MP18 Interferon and MHC II (II)",
  # 第 2 栏
  2L,  1, "category",   "Senescence",
  2L,  2, "mp",         "MP19 EpiSen",
  2L,  7, "category",   "Oncogenic",
  2L,  8, "mp",         "MP20 MYC",
  2L, 12, "category",   "Respiration",
  2L, 13, "mp",         "MP21 Respiration",
  2L, 18, "category",   "Secreted",
  2L, 19, "mp",         "MP22 Secreted I",
  2L, 20, "mp",         "MP23 Secreted II",
  2L, 25, "category",   "Cilia",
  2L, 26, "mp",         "MP24 Cilia",
  # 第 3 栏
  3L,  1, "category",   "Lineage related",
  3L,  2, "sublineage", "Neural",
  3L,  3, "mp",         "MP25 Astrocytes",
  3L,  4, "mp",         "MP26 NPC (glioma)",
  3L,  5, "mp",         "MP27 Oligo. progenitor",
  3L,  6, "mp",         "MP28 Oligo. normal",
  3L,  7, "mp",         "MP29 NPC and OPC",
  3L,  8.5, "sublineage", "Other",
  3L,  9.5, "mp",       "MP30 PDAC classical",
  3L, 10.5, "mp",       "MP31 Alveolar",
  3L, 11.5, "mp",       "MP32 Skin pigmentation",
  3L, 13, "sublineage", "Haemat.",
  3L, 14, "mp",         "MP33 RBCs",
  3L, 15, "mp",         "MP34 Platelet activation",
  3L, 16, "mp",         "MP35 Haemato. related I",
  3L, 17, "mp",         "MP36 Immunoglobulins",
  3L, 18, "mp",         "MP37 Haemato. related II",
  3L, 20, "category",   "Unassigned",
  3L, 21, "mp",         "MP38 Glutathione",
  3L, 22, "mp",         "MP39 Metal response",
  3L, 23, "mp",         "MP40 PDAC related",
  3L, 24, "mp",         "MP41 Unassigned"
)

# 6. 写出全部 CSV 文件 ---------------------------------------------------------
sim_df <- as_tibble(round(jaccard_mat, 2), .name_repair = "minimal")
colnames(sim_df) <- prog_meta$program_id
sim_df <- bind_cols(tibble(program_id = prog_meta$program_id), sim_df)

write_csv(sim_df,            file.path(data_dir, "jaccard_similarity_matrix.csv"))
write_csv(prog_meta,         file.path(data_dir, "program_metadata.csv"))
write_csv(mp_blocks,         file.path(data_dir, "mp_blocks.csv"))
write_csv(group_blocks,      file.path(data_dir, "group_blocks.csv"))
write_csv(sublineage_blocks, file.path(data_dir, "sublineage_blocks.csv"))
write_csv(mp_annotations,    file.path(data_dir, "mp_annotations.csv"))

cat("Generated synthetic NMF similarity data in:", data_dir, "\n")
cat(sprintf("Programs: %d | Off-diagonal median: %.2f | 95th pct: %.2f | Max off-diag: %.2f\n",
            n_total_prog,
            median(jaccard_mat[upper.tri(jaccard_mat)]),
            quantile(jaccard_mat[upper.tri(jaccard_mat)], 0.95),
            max(jaccard_mat[upper.tri(jaccard_mat)])))
