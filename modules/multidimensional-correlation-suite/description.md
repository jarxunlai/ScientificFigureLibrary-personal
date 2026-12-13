# 一维二维与多维 Mantel 网络相关性套件

**English title:** Multi-Scale Correlation Matrix, Cross-Heatmap and Mantel Network Suite

## Scientific question

单变量关联、跨矩阵关联及群落-环境距离关联如何分别展示？

## Description

单变量组内关联、跨矩阵（如细胞亚群×NMF因子）双向聚类关联以及群落-环境距离矩阵 Partial Mantel 网络关联如何系统呈现？提供按组着色三角相关矩阵、跨矩阵聚类热图与 Mantel 耦合网络三套独立可复用版式。

## Application

三个独立变体：分组相关矩阵、跨矩阵聚类热图、Mantel 网络与环境相关矩阵。

输入、绘图步骤与配色均在 `code/organized.R` 中；数据来源和执行边界见 `provenance.json`。

## Data profile

合成示例输入；10个运行期输入表。environment_observations.csv：100行×47列；environment_groups.csv：46行×2列
