# 模块：rda-triplot 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "rda-triplot-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 0. 路径与随机种子 -----------------------------------------------------
script_path <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
stopifnot(length(script_path) == 1L)
data_dir <- file.path(dirname(dirname(normalizePath(script_path, winslash = '/', mustWork = TRUE))), 'data')
dir.create(data_dir, showWarnings = FALSE)
set.seed(3105)
n_perm <- 499L

# 1. 模拟样方、环境和地被植物群落 -----------------------------------------
groups <- c('Reference', 'Year 2', 'Year 5', 'Year 10', 'Year 20')
group <- rep(groups, each = 10L)
n <- length(group)
sample_id <- sprintf('P%02d', seq_len(n))
moisture <- rep(c(-1.55, -0.70, -0.05, 0.66, 1.38), each = 10L) + rnorm(n, 0, 0.42)
compaction <- rep(c(0.25, 0.90, -0.92, -0.56, 0.34), each = 10L) + rnorm(n, 0, 0.52)
acidity <- rnorm(n)
nutrient <- rnorm(n)
environment <- data.frame(
  SWC = 23 + 5 * moisture, BD = 1.3 + 0.12 * compaction,
  pH = 6.2 + 0.43 * acidity, SOC = 18 + 1.9 * moisture + 2.8 * nutrient,
  TN = 1.6 + 0.18 * nutrient + rnorm(n, 0, 0.21), TP = 0.65 + rnorm(n, 0, 0.12),
  AP = 16 + 1.7 * acidity + rnorm(n, 0, 2.8), AK = 96 + rnorm(n, 0, 15)
)
# 丰度由可复现的湿度、压实度、pH 梯度及样方噪声驱动，无实测输入。
species <- c('Rush', 'Sedge', 'Bentgrass', 'Fescue', 'Plantain', 'Trefoil', 'Clover')
responses <- rbind(
  c(0.93, 0.67, -0.52, -0.85, -0.28, 0.12, 0.30),
  c(-0.49, 0.14, -0.57, 0.25, 0.69, -0.46, 0.61),
  c(-0.10, -0.20, 0.16, -0.05, 0.12, 0.37, 0.32)
)
log_mean <- cbind(moisture, compaction, acidity) %*% responses +
  matrix(rnorm(n * length(species), 0, 0.44), nrow = n)
abundance <- matrix(rpois(length(log_mean), lambda = 16 * exp(log_mean)), nrow = n,
                    dimnames = list(NULL, species))
stopifnot(all(rowSums(abundance) > 0), all(abundance >= 0))
write.csv(data.frame(sample_id, group), file.path(data_dir, 'site-groups.csv'), row.names = FALSE)
write.csv(data.frame(sample_id, environment), file.path(data_dir, 'environment.csv'), row.names = FALSE)
write.csv(data.frame(sample_id, abundance), file.path(data_dir, 'abundance.csv'), row.names = FALSE)

# 2. 基础 R 计算约束排序与环境拟合 ----------------------------------------
# Hellinger 相对丰度开方后中心化。对 Y ~ X 的矩阵拟合值做 SVD。
# 全模型使用全部环境列，简化模型预先保留模拟中设定的三项主要梯度。
y <- scale(sqrt(abundance / rowSums(abundance)), center = TRUE, scale = FALSE)
x <- scale(environment)
models <- list(Full = colnames(x), Reduced = c('SWC', 'BD', 'pH'))
permutations <- replicate(n_perm, sample.int(n))
total_ss <- sum(y^2)
site_tables <- species_tables <- vector_tables <- fit_tables <- model_tables <- list()
for (model in names(models)) {
  variables <- models[[model]]
  design <- qr(cbind(Intercept = 1, x[, variables, drop = FALSE]))
  model_df <- design$rank - 1L
  fitted <- qr.fitted(design, y)
  constrained_ss <- sum(fitted^2)
  explained <- constrained_ss / total_ss
  adjusted <- 1 - (1 - explained) * (n - 1) / (n - 1 - model_df)
  # 固定模型设计，在无约束零假设下置换样方的群落行。置换与观察统计量
  # 的总平方和和自由度相同，可直接用约束平方和比较（与总体伪 F 等价）。
  null_ss <- apply(permutations, 2, function(order) sum(qr.fitted(design, y[order, ])^2))
  model_p <- (1 + sum(null_ss >= constrained_ss)) / (n_perm + 1)
  eig <- svd(fitted, nu = 0, nv = 2)
  directions <- eig$v
  constrained_scores <- fitted %*% directions
  # 固定轴方向便于复跑和两模型对照，坐标翻转等同于图轴镜像。
  axis_sign <- sign(c(cor(x[, 'SWC'], constrained_scores[, 1]),
                     cor(x[, 'BD'], constrained_scores[, 2])))
  axis_sign[axis_sign == 0] <- 1
  directions <- sweep(directions, 2, axis_sign, '*')
  constrained_scores <- fitted %*% directions
  site_scores <- y %*% directions
  biplot_scores <- cor(x[, variables, drop = FALSE], constrained_scores)
  axis_percent <- 100 * eig$d[1:2]^2 / constrained_ss

  # r² 是对前两条样方排序轴拟合单项环境变量的决定系数。
  # 条形图在两模型中均报告所有变量，与排序图中的约束箭头互补。
  fit_design <- qr(cbind(Intercept = 1, site_scores))
  env_r2 <- colSums(qr.fitted(fit_design, x)^2) / colSums(x^2)
  env_null <- apply(permutations, 2, function(order) {
    colSums(qr.fitted(fit_design, x[order, ])^2) / colSums(x^2)
  })
  env_p <- (1 + rowSums(env_null >= env_r2)) / (n_perm + 1)
  site_tables[[model]] <- data.frame(model, sample_id, group, RDA1 = site_scores[, 1], RDA2 = site_scores[, 2])
  species_tables[[model]] <- data.frame(model, species, RDA1 = directions[, 1], RDA2 = directions[, 2])
  vector_tables[[model]] <- data.frame(model, variable = variables,
                                       RDA1 = biplot_scores[, 1], RDA2 = biplot_scores[, 2])
  fit_tables[[model]] <- data.frame(model, variable = colnames(x), r2 = env_r2, p = env_p)
  model_tables[[model]] <- data.frame(model, axis1_percent = axis_percent[1],
                                      axis2_percent = axis_percent[2], r2 = explained,
                                      adjusted_r2 = adjusted, p = model_p)
}

# 3. 保存供绘图脚本读取的轻量预计算坐标 -----------------------------------
results <- list('site-scores' = site_tables, 'species-scores' = species_tables,
                'environment-vectors' = vector_tables, 'environment-fit' = fit_tables,
                'model-summary' = model_tables)
for (name in names(results)) {
  write.csv(do.call(rbind, results[[name]]), file.path(data_dir, paste0(name, '.csv')), row.names = FALSE)
}
