# =============================================================================
# 密度与核密度散点相关矩阵（合并分箱密度 binned 与高斯核密度 kde 双模式）
# 上三角：Spearman 相关系数色块与数值（支持 rainbow / red 两套配色）
# 对角线：数学公式变量标签
# 下三角：二维分箱直方密度（"binned"）或二维高斯核密度（"kde"）
# =============================================================================

args <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", args[grep("^--file=", args)][1])
root <- dirname(dirname(normalizePath(script_file, winslash = "/")))
for (output_dir in c("figure", "result")) dir.create(file.path(root, output_dir), showWarnings = FALSE, recursive = TRUE)

source(file.path(root, "code/export.R"))
fig <- file.path(root, "figure")
dat <- file.path(root, "data")

# ---- 模式开关：可选 c("binned", "kde") 或单独指定其中一种 -------------------
lower_modes <- c("binned", "kde")
upper_palettes <- c("rainbow", "red")

d <- read.csv(file.path(dat, "nucleosome_features.csv"), check.names = FALSE)
n <- ncol(d)
r <- cor(d, method = "spearman")
labels <- expression(sp^{4*"+"}, spd^{3*"+"}, CoH^{3*"+"}, PEG, Ca^{2*"+"}, HP1*alpha, HP1*beta*"+SUV")
dens_cols <- colorRampPalette(c("white", "#17becf", "#1f77b4", "#2ca02c", "yellow", "#ff7f0e", "#d62728", "#8b0000"))(256)

for (lower_mode in lower_modes) {
  for (style in upper_palettes) {
    tile_cols <- if (style == "rainbow") {
      colorRampPalette(c("#00007f", "blue", "cyan", "green", "yellow", "#ff7f00", "red", "#7f0000"))(256)
    } else {
      colorRampPalette(c("#fff5f0", "#fcae91", "#fb6a4a", "#cb181d"))(256)
    }
    out_stem <- file.path(fig, paste0("density_matrix_", lower_mode, "_", style))
    save_base({
      layout(cbind(matrix(1:(n * n), n, n, byrow = TRUE), rep(n * n + 1, n)), widths = c(rep(1, n), 0.65))
      par(mar = c(0.85, 0.85, 0.30, 0.20), mgp = c(0.8, 0.18, 0), tcl = -0.15, ps = 12, cex = 0.92, family = "Arial")
      for (i in 1:n) for (j in 1:n) {
        if (i == j) {
          plot.new(); text(0.5, 0.5, labels[i], cex = 1.1)
        } else if (i < j) {
          plot.new()
          val <- r[i, j]
          idx <- round((pmax(0.1, pmin(0.8, val)) - 0.1) / 0.7 * 255) + 1
          rect(0, 0, 1, 1, col = tile_cols[idx], border = "grey40")
          text(0.5, 0.5, sprintf("%.2f", val), cex = 1.0, font = 2)
        } else {
          xx <- d[[j]]; yy <- d[[i]]
          if (lower_mode == "kde") {
            den <- MASS::kde2d(xx, yy, n = 65)
          } else {
            xb <- seq(min(xx), max(xx) + 1e-8, length.out = 46)
            yb <- seq(min(yy), max(yy) + 1e-8, length.out = 46)
            ix <- cut(xx, xb, labels = FALSE, include.lowest = TRUE)
            iy <- cut(yy, yb, labels = FALSE, include.lowest = TRUE)
            zz <- matrix(tabulate(ix + 45 * (iy - 1), nbins = 45 * 45), 45, 45)
            den <- list(x = (xb[-1] + xb[-length(xb)]) / 2, y = (yb[-1] + yb[-length(yb)]) / 2, z = zz)
          }
          image(den$x, den$y, den$z, col = dens_cols, xlim = c(0, 5.5), ylim = c(0, 5.5),
                axes = FALSE, xlab = "", ylab = "", useRaster = TRUE, zlim = c(0, max(den$z)))
          box(col = "grey45", lwd = 0.6)
          if (i == n) axis(1, at = c(0, 2.5, 5), cex.axis = 0.8)
          if (j == 1) axis(2, at = c(0, 2.5, 5), cex.axis = 0.8)
        }
      }
      par(mar = c(5, 0, 5, 1.4), ps = 12, cex = 0.9)
      plot.new(); plot.window(xlim = c(0, 1), ylim = c(0.1, 0.8), xaxs = "i", yaxs = "i")
      yy <- seq(0.1, 0.8, length.out = 257)
      rect(0.10, head(yy, -1), 0.62, tail(yy, -1), col = tile_cols, border = NA)
      axis(4, at = seq(0.1, 0.8, 0.1), cex.axis = 0.7)
      mtext("Spearman correlation", 4, line = 1.2, cex = 0.8)
    }, out_stem, 190, 180)
  }
}
