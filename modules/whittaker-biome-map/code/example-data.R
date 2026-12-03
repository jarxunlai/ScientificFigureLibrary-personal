# 模块：whittaker-biome-map 合成示例数据生成脚本
# 默认将生成的合成 CSV 写入第一个命令行参数目录或 R 会话临时目录，避免覆盖已安装的模块数据。
# 运行：Rscript --vanilla code/example-data.R <output-data-directory>
.data_args <- commandArgs(trailingOnly = TRUE)
.override_data_dir <- if (length(.data_args) >= 1L && nzchar(.data_args[1L])) .data_args[1L] else file.path(tempdir(), "whittaker-biome-map-data")
dir.create(.override_data_dir, showWarnings = FALSE, recursive = TRUE)
# 0. 路径与随机种子 -----------------------------------------------------
script_path <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
stopifnot(length(script_path) == 1L)
data_dir <- file.path(dirname(dirname(normalizePath(script_path, winslash = '/', mustWork = TRUE))), 'data')
dir.create(data_dir, showWarnings = FALSE)
set.seed(611)

# 1. 提取现有 maps 软件包的真实底图 ---------------------------------------
# maps 3.4.3 world 数据库使用 Natural Earth 的低分辨率国家轮廓。
# 保留各岛屿和多边形原来的顶点顺序，主绘图脚本只读取导出的 CSV。
world <- maps::map('world', plot = FALSE, fill = TRUE, wrap = TRUE)
polygon_id <- cumsum(is.na(world$x)) + 1L
keep <- is.finite(world$x) & is.finite(world$y)
world_vertices <- data.frame(polygon = polygon_id[keep], longitude = world$x[keep], latitude = world$y[keep])
write.csv(world_vertices, file.path(data_dir, 'world-vertices.csv'), row.names = FALSE)

# 2. 整理 Whittaker 图示的简化多边形 --------------------------------------
# 以下坐标按参考图轮廓近似描绘，单位为 °C 和 cm，使用共享边界点。
# 九类群系为概念性气候空间，用于展示版式，顶点不作实地分类阈值。
vertices <- list(
  'Tundra' = rbind(c(-15, 8), c(-12, 30), c(-8, 46), c(-5, 63), c(-2, 60),
                   c(0, 45), c(-3, 25), c(-5, 9)),
  'Boreal forest' = rbind(c(-2, 60), c(-1, 78), c(2, 111), c(4, 140), c(6, 155),
                         c(7, 146), c(6, 112), c(5, 90), c(4, 62), c(2, 48), c(0, 45)),
  'Temperate seasonal forest' = rbind(c(4, 62), c(5, 90), c(6, 112), c(7, 146),
                                     c(10, 174), c(15, 209), c(19, 218), c(19, 110),
                                     c(17, 104), c(14, 97), c(9, 83)),
  'Temperate rain forest' = rbind(c(10, 174), c(12, 223), c(14, 246), c(17, 273), c(19, 307),
                                 c(20, 311), c(20, 258), c(19, 218), c(15, 209)),
  'Tropical rain forest' = rbind(c(20, 240), c(20, 258), c(21, 296), c(23, 340),
                               c(25, 388), c(27, 428), c(28, 410), c(29, 352), c(30, 288),
                               c(29, 264), c(25, 243), c(22, 230)),
  'Tropical seasonal forest/savanna' = rbind(c(19, 110), c(19, 218), c(20, 258), c(20, 240),
                                           c(22, 230), c(25, 243), c(29, 264), c(30, 288),
                                           c(31, 232), c(31, 175), c(32, 120), c(31, 82),
                                           c(27, 68), c(23, 65), c(21, 60), c(19, 64)),
  'Subtropical desert' = rbind(c(16, 7), c(17, 25), c(19, 64), c(21, 60), c(23, 65),
                               c(27, 68), c(31, 82), c(32, 60), c(32, 28), c(32, 7)),
  'Temperate grassland/desert' = rbind(c(-5, 9), c(-3, 25), c(0, 45), c(2, 48), c(4, 62),
                                      c(9, 83), c(14, 97), c(13, 73), c(16, 57), c(19, 64),
                                      c(17, 25), c(16, 7)),
  'Woodland/shrubland' = rbind(c(13, 73), c(14, 97), c(17, 104), c(19, 110),
                              c(19, 64), c(16, 57))
)
biomes <- do.call(rbind, lapply(names(vertices), function(name) {
  shape <- vertices[[name]]
  data.frame(biome = name, temperature = shape[, 1], precipitation = shape[, 2])
}))
write.csv(biomes, file.path(data_dir, 'biome-vertices.csv'), row.names = FALSE)

# 3. 模拟采样点和气候配对 ------------------------------------------------
# 以陆地位置为中心生成样点；气候变量独立模拟，中心值给出区域量级示例。
# 筛掉落海的随机坐标。气候值未从坐标提取，也未逐点转录参考图。
anchors <- data.frame(
  longitude = c(-123, -110, -105, -88, -76, -97, -3, 9, 23, 44, 74, 104, 113, 133,
                -76, -63, -49, -61, 26, 34, 124, 146, 172),
  latitude = c(52, 40, 48, 39, 42, 20, 41, 51, 60, 53, 31, 42, 37, 45,
               -10, -13, -11, -34, -27, -14, -25, -32, -44),
  temperature = c(6, 11, 5, 14, 10, 20, 15, 9, 3, 6, 14, 3, 13, 4,
                  19, 24, 26, 17, 17, 23, 25, 17, 11),
  precipitation = c(126, 41, 40, 108, 117, 96, 51, 73, 62, 48, 75, 44, 82, 62,
                    119, 167, 173, 88, 45, 88, 33, 72, 81),
  n = c(4, 7, 6, 9, 7, 4, 6, 11, 5, 5, 6, 5, 11, 6, 4, 5, 6, 4, 3, 3, 3, 4, 2)
)
point_tables <- vector('list', nrow(anchors))
for (i in seq_len(nrow(anchors))) {
  anchor <- anchors[i, ]
  count <- anchor$n
  lon <- rnorm(count * 12L, anchor$longitude, 1.8)
  lat <- rnorm(count * 12L, anchor$latitude, 1.4)
  land <- which(!is.na(maps::map.where('world', lon, lat)))
  stopifnot(length(land) >= count)
  pick <- head(land, count)
  point_tables[[i]] <- data.frame(
    longitude = lon[pick], latitude = lat[pick],
    temperature = rnorm(count, anchor$temperature, 1.65),
    precipitation = pmax(8, rnorm(count, anchor$precipitation, 15))
  )
}
sites <- do.call(rbind, point_tables)
sites$site_id <- sprintf('S%03d', seq_len(nrow(sites)))
sites$hemisphere <- ifelse(sites$latitude >= 0, 'North Hemisphere', 'South Hemisphere')
sites <- sites[, c('site_id', 'hemisphere', 'longitude', 'latitude', 'temperature', 'precipitation')]
write.csv(sites, file.path(data_dir, 'sampling-sites.csv'), row.names = FALSE)
