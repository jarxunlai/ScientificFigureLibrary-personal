# 模块：treatment-swimmer 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "treatment-swimmer-data")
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
set.seed(20250409)

# 2. 生成 36 例合成患者的 5 项基线临床/分子注释 ---------------------------------
# 所有患者编号、用药时长、治疗顺序、疗效与注释均为独立生成的合成示例数据。
n <- 36L
patient_ids <- sprintf("P%02d", seq_len(n))

# 预设从短到长的 CDK4/6i + ET 治疗时长（月），使泳道按首段时长自然梯度排布
cdk_months <- round(c(
  1.1, 1.3, 1.7, 2.0, 2.4, 2.6, 2.7, 2.9, 3.0, 3.3,
  3.4, 3.5, 3.6, 3.7, 3.9, 4.1, 4.3, 4.5, 4.7, 5.2,
  6.4, 6.9, 7.2, 7.6, 8.2, 8.7, 8.9, 9.1, 9.2, 9.6,
  10.1, 11.4, 12.2, 14.3, 15.1, 16.4, 21.8, 31.2
)[seq_len(n)], 1)

# 调整末尾 5 例为更贴近参考图底部的经典长随访分布
cdk_months[32:36] <- c(14.3, 15.1, 16.4, 21.8, 31.2)

patients <- data.frame(
  patient = patient_ids,
  previous_platinum = sample(c("Yes", "No"), n, TRUE, c(0.14, 0.86)),
  endocrine_agent = sample(c("Fulvestrant", "Aromatase inhibitor"), n, TRUE, c(0.38, 0.62)),
  cdk_agent = sample(c("Palbociclib", "Abemaciclib", "Ribociclib"), n, TRUE, c(0.68, 0.16, 0.16)),
  brca2_zygosity = sample(c("LOH", "No LOH", "NE"), n, TRUE, c(0.56, 0.22, 0.22)),
  treatment_line = sample(c("1", "2", "3+"), n, TRUE, c(0.64, 0.22, 0.14)),
  stringsAsFactors = FALSE
)

# 3. 生成多线治疗段（CDK4/6i + ET、中间治疗线、PARPi）与事件标记 ----------------
# 上半区与中段保持总时长 <= 48 月，底部数例跨越 68–83 月以呈现典型长程随访格局
intervening_total <- c(
  0.0, 12.6, 18.8, 11.2, 7.6, 0.0, 15.2, 0.0, 23.6, 30.8,
  0.0, 5.2, 0.0, 18.4, 6.2, 2.2, 3.6, 28.0, 24.4, 21.8,
  1.4, 3.1, 8.6, 11.8, 0.0, 12.0, 0.0, 0.0, 7.0, 2.8,
  0.0, 52.8, 10.6, 0.0, 45.4, 6.4
)

parpi_months <- c(
  6.5, 11.2, 11.8, 7.1, 6.9, 6.5, 3.4, 15.1, 2.6, 6.8,
  34.2, 5.8, 11.1, 3.1, 12.2, 8.9, 10.6, 15.8, 8.9, 10.1,
  11.8, 8.2, 3.5, 9.6, 11.5, 6.4, 6.2, 12.8, 9.8, 12.2,
  15.6, 16.4, 53.2, 51.8, 15.1, 5.4
)

# 明确指定 3 例底部长程 PARPi 为持续治疗中 (Ongoing)
ongoing_idx <- c(33L, 34L)

segment_list <- vector("list", n)
event_list <- vector("list", n)

response_levels <- c("Stable disease", "Partial response", "Complete response")
stop_levels <- c("Progression", "Toxicity / MD preference")

for (i in seq_len(n)) {
  pid <- patient_ids[i]
  t1_end <- cdk_months[i]
  gap_len <- intervening_total[i]
  t2_start <- t1_end + gap_len
  t2_end <- t2_start + parpi_months[i]

  segs_i <- data.frame(
    patient = pid,
    treatment = "CDK4/6i + ET",
    start = 0.0,
    end = t1_end,
    stringsAsFactors = FALSE
  )

  # 若存在中间治疗线，按时长拆分为 1–3 段浅灰条带（段间留微小间隔模拟多线切换）
  if (gap_len > 0) {
    n_inter <- if (gap_len >= 22) 3L else if (gap_len >= 9) 2L else 1L
    if (n_inter == 1L) {
      segs_i <- rbind(segs_i, data.frame(
        patient = pid,
        treatment = "Treatment lines between CDK4/6i and PARPi",
        start = t1_end + 0.3,
        end = t2_start - 0.3,
        stringsAsFactors = FALSE
      ))
    } else {
      cuts <- sort(runif(n_inter - 1L, 0.25, 0.75))
      pts <- c(0, cuts, 1) * gap_len
      for (k in seq_len(n_inter)) {
        s_k <- t1_end + pts[k] + 0.35
        e_k <- t1_end + pts[k + 1L] - 0.35
        if (e_k > s_k + 0.4) {
          segs_i <- rbind(segs_i, data.frame(
            patient = pid,
            treatment = "Treatment lines between CDK4/6i and PARPi",
            start = s_k,
            end = e_k,
            stringsAsFactors = FALSE
          ))
        }
      }
    }
  }

  segs_i <- rbind(segs_i, data.frame(
    patient = pid,
    treatment = "PARPi",
    start = t2_start,
    end = t2_end,
    stringsAsFactors = FALSE
  ))
  segment_list[[i]] <- segs_i

  # 事件标记：首段疗效（长度足够时显示）+ 首段停药原因 + PARPi 疗效 + 末段停药或持续箭头
  ev_rows <- list()

  if (t1_end >= 4.4) {
    resp_x1 <- min(t1_end - 1.9, max(1.6, t1_end * runif(1L, 0.38, 0.56)))
    ev_rows[[length(ev_rows) + 1L]] <- data.frame(
      patient = pid,
      month = round(resp_x1, 1),
      event_group = "Response",
      event = sample(response_levels, 1L, prob = c(0.35, 0.48, 0.17)),
      stringsAsFactors = FALSE
    )
  }

  ev_rows[[length(ev_rows) + 1L]] <- data.frame(
    patient = pid,
    month = round(t1_end, 1),
    event_group = "Stop",
    event = sample(stop_levels, 1L, prob = c(0.76, 0.24)),
    stringsAsFactors = FALSE
  )

  if (parpi_months[i] >= 3.8) {
    ev_rows[[length(ev_rows) + 1L]] <- data.frame(
      patient = pid,
      month = round(t2_start + parpi_months[i] * runif(1L, 0.22, 0.50), 1),
      event_group = "Response",
      event = sample(response_levels, 1L, prob = c(0.30, 0.50, 0.20)),
      stringsAsFactors = FALSE
    )
  }

  if (i %in% ongoing_idx) {
    ev_rows[[length(ev_rows) + 1L]] <- data.frame(
      patient = pid,
      month = round(t2_end, 1),
      event_group = "Ongoing",
      event = "Ongoing",
      stringsAsFactors = FALSE
    )
  } else {
    ev_rows[[length(ev_rows) + 1L]] <- data.frame(
      patient = pid,
      month = round(t2_end, 1),
      event_group = "Stop",
      event = sample(stop_levels, 1L, prob = c(0.74, 0.26)),
      stringsAsFactors = FALSE
    )
  }

  event_list[[i]] <- do.call(rbind, ev_rows)
}

segments <- do.call(rbind, segment_list)
events <- do.call(rbind, event_list)
segments$start <- round(segments$start, 2)
segments$end <- round(segments$end, 2)
events$month <- round(events$month, 2)

# 4. 写出三个独立输入 CSV ------------------------------------------------------
write.csv(patients, file.path(data_dir, "patients.csv"), row.names = FALSE)
write.csv(segments, file.path(data_dir, "segments.csv"), row.names = FALSE)
write.csv(events, file.path(data_dir, "events.csv"), row.names = FALSE)
