# Provenance and scope

Visual inspiration: https://stuartlab.org/signac/articles/visualization.html
Reference label: Signac CoveragePlot / transPlotR 范式 · 多细胞群覆盖峰轨 + 基因结构 + Peak-Gene 弧线

Third-party source images, article text, PDFs, and original tutorial implementations are not distributed or relicensed. The submitted R scripts are clean-room plotting-layer implementations with portable relative input paths and explicit/temporary output handling.

Inputs are independently generated synthetic examples for demonstrating the plotting layer. Upstream analytical workflows were not executed and scientific conclusions were not assessed. Local Library selectors, approval receipts, raw logs, and machine-local paths are excluded.

Visual comparison notes: 忠实复现 Signac CoveragePlot 官方范式（coverage-ref-11.png）：采用 5 层共享 chr2 碱基坐标的垂直堆叠轨道，顶层配对 10 类细胞彩色覆盖度曲线与右侧逐行对齐的水平基因表达小提琴图，中层为单细胞片段稀疏瓦片与红棕分级图例，下层依次为负链方向箭头基因外显子轨、深灰 Peak 条带以及按 score（0.0–1.0）灰蓝渐变的向下平滑连接弧。

Code: MIT. Synthetic data, generated preview PNG, thumbnail, and documentation: CC BY 4.0. External reference material is outside these licenses.
