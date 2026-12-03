# 模块：communication-chord 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "communication-chord-data")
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

script_dir <- resolve_script_dir()
project_dir <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = FALSE)
data_dir <- .override_data_dir
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# 2. 固定随机种子与配色/面板元信息 ---------------------------------------------
set.seed(20261203)

focal_meta <- tibble(
  focal_cell = c("AH", "CHOLs", "HSCs", "FIBs", "SMCs"),
  col_index  = 1:5,
  focal_hex  = c("#2C405E", "#992323", "#FCD299", "#111111", "#7CA694")
)

treatment_meta <- tibble(
  treatment   = c("OA", "PA", "TGF-β1"),
  block_index = 1:3,
  treat_hex   = c("#9E7318", "#4F7874", "#B86B6B")
)

# 3. 构造与参考图结构一致的合成细胞通讯矩阵（3处理 × 2方向 × 5焦细胞） -----------
# 每个面板定义拟态的配对细胞亚群及多条增强/减弱的双向信号通道
panel_specs <- list(
  # OA - Enforced
  list(tr = "OA", dir = "Enforced", fc = "AH",    partners = c("cAH", "FH1", "HB2"),                          density = "moderate"),
  list(tr = "OA", dir = "Enforced", fc = "CHOLs", partners = c("HB2", "FIB", "HSC"),                          density = "dense"),
  list(tr = "OA", dir = "Enforced", fc = "HSCs",  partners = c("CHOL", "HB2", "HB1", "FIB", "SMC"),           density = "dense"),
  list(tr = "OA", dir = "Enforced", fc = "FIBs",  partners = c("HSC", "DC", "CHOL", "cAH", "HB2", "HB1"),     density = "heavy"),
  list(tr = "OA", dir = "Enforced", fc = "SMCs",  partners = c("HSC"),                                        density = "minimal"),
  # OA - Reduced
  list(tr = "OA", dir = "Reduced",  fc = "AH",    partners = c("CHOL", "DC", "HSC", "SMC", "FIB", "HB1"),     density = "heavy"),
  list(tr = "OA", dir = "Reduced",  fc = "CHOLs", partners = c("DC", "SMC", "HB1", "FH1", "cAH", "AH"),       density = "heavy"),
  list(tr = "OA", dir = "Reduced",  fc = "HSCs",  partners = c("FH1", "cAH", "AH", "DC"),                     density = "moderate"),
  list(tr = "OA", dir = "Reduced",  fc = "FIBs",  partners = c("FH1", "AH", "SMC"),                           density = "moderate"),
  list(tr = "OA", dir = "Reduced",  fc = "SMCs",  partners = c("FIB", "HB1", "HB2", "FH1", "cAH", "AH", "CHOL", "DC"), density = "dense"),
  # PA - Enforced
  list(tr = "PA", dir = "Enforced", fc = "AH",    partners = c("HB1", "HSC"),                                 density = "fan"),
  list(tr = "PA", dir = "Enforced", fc = "CHOLs", partners = c("HB1", "FIB"),                                 density = "sparse"),
  list(tr = "PA", dir = "Enforced", fc = "HSCs",  partners = c("AH", "HB1", "SMC"),                           density = "moderate"),
  list(tr = "PA", dir = "Enforced", fc = "FIBs",  partners = c("DC", "CHOL", "FH1", "HB2", "HB1"),            density = "heavy"),
  list(tr = "PA", dir = "Enforced", fc = "SMCs",  partners = c("HSC", "FH1", "HB2", "HB1"),                   density = "dense"),
  # PA - Reduced
  list(tr = "PA", dir = "Reduced",  fc = "AH",    partners = c("CHOL", "DC", "SMC", "FIB", "HB2", "FH1", "cAH"), density = "heavy"),
  list(tr = "PA", dir = "Reduced",  fc = "CHOLs", partners = c("DC", "HSC", "SMC", "HB2", "FH1", "cAH", "AH"), density = "heavy"),
  list(tr = "PA", dir = "Reduced",  fc = "HSCs",  partners = c("FIB", "HB2", "FH1", "cAH", "CHOL", "DC"),     density = "dense"),
  list(tr = "PA", dir = "Reduced",  fc = "FIBs",  partners = c("cAH", "AH", "HSC", "SMC"),                    density = "moderate"),
  list(tr = "PA", dir = "Reduced",  fc = "SMCs",  partners = c("FIB", "cAH", "AH", "CHOL", "DC"),             density = "dense"),
  # TGF-β1 - Enforced
  list(tr = "TGF-β1", dir = "Enforced", fc = "AH",    partners = c("cAH", "HB2", "HB1", "FIB", "SMC", "HSC"), density = "heavy"),
  list(tr = "TGF-β1", dir = "Enforced", fc = "CHOLs", partners = c("HB2", "SMC"),                             density = "fan"),
  list(tr = "TGF-β1", dir = "Enforced", fc = "HSCs",  partners = c("DC", "AH", "cAH", "SMC"),                 density = "dense"),
  list(tr = "TGF-β1", dir = "Enforced", fc = "FIBs",  partners = c("AH", "cAH"),                              density = "sparse"),
  list(tr = "TGF-β1", dir = "Enforced", fc = "SMCs",  partners = c("HSC", "DC", "CHOL", "AH", "cAH", "FH1", "HB2", "HB1"), density = "dense"),
  # TGF-β1 - Reduced
  list(tr = "TGF-β1", dir = "Reduced",  fc = "AH",    partners = c("CHOL", "DC", "FH1"),                      density = "fan"),
  list(tr = "TGF-β1", dir = "Reduced",  fc = "CHOLs", partners = c("DC", "HSC", "FIB", "HB1", "FH1", "cAH", "AH"), density = "heavy"),
  list(tr = "TGF-β1", dir = "Reduced",  fc = "HSCs",  partners = c("FIB", "HB1", "HB2", "FH1", "CHOL"),       density = "dense"),
  list(tr = "TGF-β1", dir = "Reduced",  fc = "FIBs",  partners = c("HB1", "HB2", "FH1", "CHOL", "DC", "HSC", "SMC"), density = "heavy"),
  list(tr = "TGF-β1", dir = "Reduced",  fc = "SMCs",  partners = c("FIB"),                                    density = "minimal")
)

build_panel_links <- function(spec) {
  partners <- spec$partners
  n_p <- length(partners)

  if (spec$density == "minimal") {
    return(tibble(
      treatment    = spec$tr,
      direction    = spec$dir,
      focal_cell   = spec$fc,
      partner_cell = partners[1L],
      partner_ord  = 1L,
      chord_id     = 1L,
      signal_flow  = "none",
      weight       = 0.0
    ))
  }

  rows <- list()
  cid <- 1L
  for (i in seq_len(n_p)) {
    p <- partners[i]
    if (spec$density == "sparse") {
      n_out <- sample(1:2, 1L)
      n_in  <- sample(1:2, 1L)
      w_out <- runif(n_out, 0.25, 0.55)
      w_in  <- runif(n_in, 0.20, 0.45)
    } else if (spec$density == "fan") {
      n_out <- sample(4:6, 1L)
      n_in  <- sample(4:7, 1L)
      w_out <- runif(n_out, 0.14, 0.42)
      w_in  <- runif(n_in, 0.14, 0.38)
    } else if (spec$density == "moderate") {
      n_out <- sample(2:3, 1L)
      n_in  <- sample(2:3, 1L)
      w_out <- runif(n_out, 0.28, 0.85)
      w_in  <- runif(n_in, 0.20, 0.65)
    } else if (spec$density == "dense") {
      n_out <- sample(2:4, 1L)
      n_in  <- sample(2:3, 1L)
      w_out <- runif(n_out, 0.35, 1.05)
      w_in  <- runif(n_in, 0.25, 0.85)
    } else {
      # heavy: bold dominant ribbons plus fine background links
      n_out <- sample(2:4, 1L)
      n_in  <- sample(2:3, 1L)
      w_out <- c(runif(1L, 1.0, 1.8), runif(n_out - 1L, 0.25, 0.85))
      w_in  <- runif(n_in, 0.20, 0.75)
    }

    for (w in w_out) {
      rows[[length(rows) + 1L]] <- tibble(
        treatment = spec$tr, direction = spec$dir, focal_cell = spec$fc,
        partner_cell = p, partner_ord = i, chord_id = cid,
        signal_flow = "outgoing", weight = round(w, 4)
      )
      cid <- cid + 1L
    }
    for (w in w_in) {
      rows[[length(rows) + 1L]] <- tibble(
        treatment = spec$tr, direction = spec$dir, focal_cell = spec$fc,
        partner_cell = p, partner_ord = i, chord_id = cid,
        signal_flow = "incoming", weight = round(w, 4)
      )
      cid <- cid + 1L
    }
  }
  bind_rows(rows)
}

chord_links <- bind_rows(lapply(panel_specs, build_panel_links))

# 4. 写出标准 CSV 数据文件 -----------------------------------------------------
write_csv(focal_meta, file.path(data_dir, "focal_cells.csv"))
write_csv(treatment_meta, file.path(data_dir, "treatments.csv"))
write_csv(chord_links, file.path(data_dir, "chord_links.csv"))

message("Generated synthetic datasets in: ", data_dir)
