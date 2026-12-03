# 模块：marker-lollipop-go 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "marker-lollipop-go-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 1. 定位示例数据目录 ---------------------------------------------------------
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0L) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE))
} else {
  file.path(getwd(), "code")
}
data_dir <- .override_data_dir
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

# 2. 构造 17 种泛化细胞状态的标记基因计数与 GO 富集示例值 ---------------------
# 完全独立构造的合成演示表：每种状态对应一个代表性 GO 主题、标记基因数与富集 P 值。
set.seed(20261215)

marker_go <- data.frame(
  cell_type = c(
    "Cycling progenitor", "Resting progenitor", "Early epithelial", "Basal epithelial",
    "Secretory epithelial", "Ciliated epithelial", "Surface epithelial", "Matrix fibroblast",
    "Remodeling fibroblast", "Contractile fibroblast", "Early endothelial", "Mature endothelial",
    "Support stromal", "Early myogenic", "Differentiated myogenic", "Early neural", "Differentiated neural"
  ),
  marker_count = c(1465, 1295, 1075, 1160, 860, 185, 620, 930, 1545, 880, 1275, 1010, 595, 745, 1005, 545, 870),
  go_term = c(
    "DNA replication", "Regulation of cell cycle", "Epithelial cell differentiation", "Cell junction assembly",
    "Vesicle-mediated transport", "Cilium organization", "Cell morphogenesis", "Extracellular matrix organization",
    "Collagen fibril organization", "Actin filament organization", "Endothelial cell differentiation", "Cell-cell adhesion",
    "Response to mechanical stimulus", "Muscle cell differentiation", "Muscle contraction", "Neuron projection development", "Axon development"
  ),
  p_value = 10^(-c(36.5, 22.8, 19.6, 21.8, 16.5, 7.2, 12.1, 17.6, 25.0, 6.8, 20.9, 15.6, 21.1, 14.8, 33.8, 32.1, 13.2)),
  row_order = seq_len(17),
  stringsAsFactors = FALSE
)

# 3. 写入 CSV 数据文件 --------------------------------------------------------
write.csv(marker_go, file.path(data_dir, "marker_go.csv"), row.names = FALSE)
