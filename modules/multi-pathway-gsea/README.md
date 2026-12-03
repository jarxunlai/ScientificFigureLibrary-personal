# 多通路 GSEA 富集曲线与分层基因排序条形码图

Multi-Pathway GSEA Running Enrichment Curve and Gene-Rank Barcode Plot

在全基因组差异排序列表中，多个关键信号通路（正向与负向富集）的运行富集得分轨迹、峰值排序位置及成员基因分布如何直观对比？

## 应用场景

- 适用于转录组、蛋白质组或单细胞差异分析中，在同一坐标系下并排展示 3–6 条代表性通路的 GSEA 富集趋势、基因命中密度轨道及标准化富集统计量（NES、P 值与基因数）。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, patchwork, ragg, readr, scales。

## 输入与执行范围

合成示例输入；3 个运行期 CSV 表：gsea_curves.csv（7029 行×3 列）；gsea_hits.csv（500 行×2 列）；gsea_summary.csv（5 行×10 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![多通路 GSEA 富集曲线与分层基因排序条形码图](preview.png)
