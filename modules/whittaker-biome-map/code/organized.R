# 模块：whittaker-biome-map
# 输入：相对本模块根目录的 data/*.csv（不依赖调用者当前工作目录）。
# 输出：写入第一个命令行参数指定的输出目录；未传参数时写入本次 R 会话临时目录，不回写模块目录。
# 运行：Rscript --vanilla code/organized.R <output-directory>
.out_args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(.out_args) >= 1L && nzchar(.out_args[1L])) .out_args[1L] else file.path(tempdir(), "whittaker-biome-map")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
# 0. 环境与输出 ---------------------------------------------------------
# 从任意工作目录以 Rscript --vanilla 运行。本地 CSV 由同目录 example-data.R 生成。
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
script_path <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
stopifnot(length(script_path) == 1L)
root <- dirname(dirname(normalizePath(script_path, winslash = '/', mustWork = TRUE)))
data_dir <- file.path(root, 'data')
width <- 11.4
height <- width * 1099 / 1080

# 1. 读入多边形、站点与一致的编码 -----------------------------------------
world <- read.csv(file.path(data_dir, 'world-vertices.csv'))
biomes <- read.csv(file.path(data_dir, 'biome-vertices.csv'))
sites <- read.csv(file.path(data_dir, 'sampling-sites.csv'))
hemisphere_colours <- c('North Hemisphere' = '#4961C9', 'South Hemisphere' = '#B12827')
biome_colours <- c(
  'Tundra' = '#CBE1DC', 'Boreal forest' = '#B0C893',
  'Temperate seasonal forest' = '#A1B66F', 'Temperate rain forest' = '#86A963',
  'Tropical rain forest' = '#4E792B', 'Tropical seasonal forest/savanna' = '#9D961E',
  'Subtropical desert' = '#D3BB5A', 'Temperate grassland/desert' = '#F2D580',
  'Woodland/shrubland' = '#BB6E42'
)
stopifnot(!anyDuplicated(sites$site_id), setequal(sites$hemisphere, names(hemisphere_colours)),
          all((sites$latitude >= 0) == (sites$hemisphere == 'North Hemisphere')),
          setequal(biomes$biome, names(biome_colours)),
          all(sites$longitude >= -180 & sites$longitude <= 180),
          all(sites$latitude >= -90 & sites$latitude <= 90))
biomes$biome <- factor(biomes$biome, levels = names(biome_colours))

# 2. 以半球编码呈现世界采样分布 --------------------------------------------
map_plot <- ggplot() +
  geom_polygon(data = world, aes(longitude, latitude, group = polygon), fill = '#CCCCCC') +
  geom_point(data = sites, aes(longitude, latitude, colour = hemisphere), size = 2.0, alpha = 0.94) +
  annotate('text', x = -176, y = 83, label = '(a)', size = 5.2, fontface = 'bold', hjust = 0) +
  scale_colour_manual(values = hemisphere_colours, guide = 'none') +
  coord_cartesian(xlim = c(-180, 180), ylim = c(-89, 86), expand = FALSE) +
  theme_void() + theme(plot.margin = margin(13, 17, 7, 17))

# 3. 年均温、年降水与九类示意群系 -----------------------------------------
climate_plot <- ggplot() +
  geom_polygon(data = biomes, aes(temperature, precipitation, fill = biome),
               colour = 'white', linewidth = 0.18) +
  geom_point(data = sites, aes(temperature, precipitation, colour = hemisphere), size = 1.73, alpha = 0.82) +
  scale_fill_manual(values = biome_colours, guide = 'none') +
  scale_colour_manual(values = hemisphere_colours, guide = 'none') +
  scale_x_continuous(breaks = seq(-10, 30, 10), expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = seq(0, 400, 100), expand = expansion(mult = 0)) +
  coord_cartesian(xlim = c(-16, 33), ylim = c(0, 440)) +
  labs(x = 'Temperature (°C)', y = 'Precipitation (cm)', tag = '(b)') +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = 'black'), axis.line = element_line(linewidth = 0.5),
        plot.tag = element_text(face = 'bold', size = 14),
        plot.margin = margin(10, 2, 10, 14))

# 4. 将群系和半球两列图例与气候区并排放置 ----------------------------------
biome_legend <- data.frame(biome = names(biome_colours), y = seq(9.1, 1.1, by = -1))
biome_key <- ggplot(biome_legend, aes(y = y)) +
  geom_tile(aes(x = 0.34, fill = biome), width = 0.28, height = 0.52) +
  geom_text(aes(x = 0.70, label = biome), size = 3.44, hjust = 0) +
  annotate('text', x = 0.17, y = 10.15, label = 'Biome types', size = 4.22,
           fontface = 'bold', hjust = 0) +
  scale_fill_manual(values = biome_colours, guide = 'none') +
  coord_cartesian(xlim = c(0, 6.4), ylim = c(0, 11.6), expand = FALSE) +
  theme_void() + theme(plot.margin = margin(22, 0, 22, 3))

hemisphere_legend <- data.frame(hemisphere = names(hemisphere_colours), y = c(6.75, 5.75))
hemisphere_key <- ggplot(hemisphere_legend, aes(y = y, fill = hemisphere, colour = hemisphere)) +
  geom_tile(aes(x = 0.63), width = 1.12, height = 0.55, alpha = 0.18, colour = NA) +
  geom_point(aes(x = 0.63), size = 2.15) +
  geom_text(aes(x = 1.36, label = hemisphere), colour = 'black', size = 3.43, hjust = 0) +
  annotate('text', x = 0.10, y = 8.00, label = 'Study hemisphere', size = 4.20,
           fontface = 'bold', hjust = 0) +
  scale_fill_manual(values = hemisphere_colours, guide = 'none') +
  scale_colour_manual(values = hemisphere_colours, guide = 'none') +
  coord_cartesian(xlim = c(0, 6.10), ylim = c(0, 11.6), expand = FALSE) +
  theme_void() + theme(plot.margin = margin(22, 13, 22, 1))

# 5. 组合与导出 ---------------------------------------------------------
climate_row <- wrap_plots(climate_plot, biome_key, hemisphere_key, nrow = 1,
                          widths = c(0.49, 0.275, 0.235))
figure <- wrap_plots(wrap_elements(full = map_plot), climate_row,
                     ncol = 1, heights = c(0.59, 0.41))
ggsave(file.path(output_root, "preview.png"), plot = figure, device = ragg::agg_png,
       width = width, height = height, dpi = 300, bg = 'white')
ggsave(file.path(output_root, "figure.pdf"), plot = figure, device = grDevices::cairo_pdf,
       width = width, height = height, bg = 'white')
