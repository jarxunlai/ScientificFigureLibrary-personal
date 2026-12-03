# 模块：enrichment-rose 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "enrichment-rose-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 1. 定位示例数据输出目录 -----------------------------------------------------
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0L) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE))
} else {
  file.path(getwd(), "code")
}
figure_dir <- dirname(script_dir)
data_dir <- .override_data_dir
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

# 2. 构造三类细胞 × 三种处理条件的极坐标通路富集示例数据 -----------------------
# 完全独立构造的合成通路富集演示表，用于复刻三扇区玫瑰图结构，不含真实实验数据。
set.seed(20261214)

make_sector <- function(cell_type, treatment, pathways, scores, highlights) {
  stopifnot(
    length(pathways) == length(scores),
    length(pathways) == length(highlights)
  )
  # 按扇区内顺时针由小到大排序，形成参考图中的螺旋玫瑰轮廓
  ord <- order(scores)
  data.frame(
    cell_type = cell_type,
    treatment = treatment,
    pathway = pathways[ord],
    neg_log10_padj = round(scores[ord], 2),
    highlight = highlights[ord],
    sector_rank = seq_along(ord),
    stringsAsFactors = FALSE
  )
}

rows <- list(
  # --- 1) AH-like ---
  make_sector(
    "AH-like", "OA",
    pathways = c(
      "Statin inhibition of\ncholesterol production",
      "PPAR-α pathway",
      "VEGFA-VEGFR2 signaling",
      "Fatty acid transporters",
      "Adipogenesis",
      "PPAR signaling",
      "Lipid homeostasis",
      "Cell-specific response",
      "Gastrin signaling",
      "IL-18 signaling"
    ),
    scores = c(1.05, 1.35, 1.65, 1.95, 2.35, 2.75, 3.15, 3.60, 4.15, 5.10),
    highlights = c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE)
  ),
  make_sector(
    "AH-like", "TGF-β1",
    pathways = c(
      "Apoptosis (Notch3)",
      "Muscle contraction",
      "Focal adhesion",
      "Selenium network",
      "G13 signaling",
      "Actin cytoskeleton",
      "Unfolded protein response",
      "ECM remodeling",
      "MAPK cascade",
      "VEGFA-VEGFR2"
    ),
    scores = c(1.55, 1.80, 2.05, 2.35, 2.70, 3.10, 3.65, 4.35, 5.35, 6.90),
    highlights = c(TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE)
  ),
  make_sector(
    "AH-like", "PA",
    pathways = c(
      "Steroid biosynthesis",
      "Nuclear receptors",
      "Cell-specific response",
      "Selenium micronutrient",
      "Vitamin B12 metabolism",
      "NF-κB survival signaling",
      "TNF-α signaling",
      "Folate metabolism",
      "Glucocorticoid receptor",
      "IL-18 signaling"
    ),
    scores = c(1.45, 1.75, 2.05, 2.40, 2.80, 3.25, 3.75, 4.40, 5.20, 6.70),
    highlights = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE)
  ),

  # --- 2) Hepatic stellate cell-like ---
  make_sector(
    "Hepatic stellate cell-like", "OA",
    pathways = c(
      "Statin inhibition of\ncholesterol production",
      "Apoptosis",
      "Nuclear receptors",
      "Angiogenesis",
      "Composition of lipid\nparticles",
      "Neovascularization",
      "PPAR-α pathway",
      "EMT regulation",
      "PPAR signaling",
      "VEGFA-VEGFR2 signaling"
    ),
    scores = c(0.95, 1.20, 1.48, 1.78, 2.08, 2.42, 2.78, 3.20, 3.65, 4.15),
    highlights = c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE)
  ),
  make_sector(
    "Hepatic stellate cell-like", "TGF-β1",
    pathways = c(
      "Selenium network",
      "Fatty liver pathway",
      "Translation factors",
      "Androgen receptor",
      "Actin cytoskeleton",
      "Ferroptosis",
      "Autophagy regulation",
      "Electron transport chain",
      "Proteasome degradation",
      "VEGFA-VEGFR2"
    ),
    scores = c(1.50, 1.75, 2.05, 2.38, 2.75, 3.18, 3.70, 4.40, 5.45, 7.05),
    highlights = c(FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE)
  ),
  make_sector(
    "Hepatic stellate cell-like", "PA",
    pathways = c(
      "Nuclear receptors",
      "Cholesterol metabolism",
      "Laminopathy pathway",
      "IL-18 signaling",
      "Adipogenesis",
      "Statin inhibition of\ncholesterol",
      "NRF2 pathway",
      "Matrix organization",
      "Wnt signaling",
      "Endochondral ossification"
    ),
    scores = c(1.00, 1.25, 1.52, 1.80, 2.12, 2.48, 2.90, 3.40, 4.05, 4.95),
    highlights = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE)
  ),

  # --- 3) Ductal cell-like ---
  make_sector(
    "Ductal cell-like", "OA",
    pathways = c(
      "Protein folding",
      "Laminopathy pathway",
      "Ion homeostasis",
      "Statin inhibition of\ncholesterol production",
      "Unfolded protein response",
      "Cell-specific response",
      "Adipogenesis",
      "Gastrin signaling",
      "VEGFA-VEGFR2",
      "IL-18 signaling"
    ),
    scores = c(0.95, 1.18, 1.42, 1.70, 2.02, 2.38, 2.80, 3.40, 4.65, 6.80),
    highlights = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, TRUE)
  ),
  make_sector(
    "Ductal cell-like", "TGF-β1",
    pathways = c(
      "Prolactin signaling",
      "TGF-β signaling (EMT)",
      "Cardiomyopathy",
      "Glomerulosclerosis",
      "TGF-β signaling",
      "Unfolded protein response",
      "Cell adhesion",
      "G13 signaling",
      "Oxidative stress",
      "VEGFA-VEGFR2"
    ),
    scores = c(1.30, 1.58, 1.88, 2.20, 2.55, 2.95, 3.40, 3.95, 4.75, 5.95),
    highlights = c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE)
  ),
  make_sector(
    "Ductal cell-like", "PA",
    pathways = c(
      "Selenium network",
      "Immune response signaling",
      "NF-κB survival signaling",
      "Adipogenesis",
      "Acute inflammatory response",
      "Fatty liver pathway",
      "Electron transport chain",
      "Nuclear receptors",
      "Cytokine signaling",
      "IL-18 signaling"
    ),
    scores = c(1.25, 1.58, 1.92, 2.30, 2.75, 3.25, 3.90, 4.70, 5.70, 7.15),
    highlights = c(FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE)
  )
)

enrichment <- do.call(rbind, rows)
rownames(enrichment) <- NULL

# 3. 写入 CSV 数据文件 --------------------------------------------------------
write.csv(enrichment, file.path(data_dir, "enrichment_rose.csv"), row.names = FALSE)
