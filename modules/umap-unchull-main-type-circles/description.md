# 单细胞UMAP大群虚线非凸包

**English title:** UMAP with dashed non-convex hulls around main cell types

## Scientific question

如何在 UMAP 上同时显示亚群点色与编号，并用虚线非凸包把大群轮廓圈出来。

## Description

用 ggunchull::stat_unchull 按大群画虚线非凸包，点按亚群着色，同时标注亚群编号与大群名，左下角 tidydr 小箭头轴。代码为线性脚本，无自写绘图函数。

## Application

Show broad cell-type territories around subclusters in a synthetic embedding.

## Data profile

Synthetic cell-level coordinates with subcluster and main-cell-type columns.
