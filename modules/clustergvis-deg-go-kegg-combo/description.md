# 差异基因聚类热图加GO和KEGG注释

**English title:** Clustered DEG heatmap with GO and KEGG annotation

## Scientific question

KRAS_G12D 相对 WT 的显著 DEG 按表达模式聚成哪几类，每类对应什么 GO/KEGG 功能？本条目只复刻该版式，不证明该生物学结论。

## Description

ClusterGVis visCluster(plotType=both) 风格的 DEG 聚类热图：左侧 cluster 中位折线与灰色梯形连接，中间 14 列 WT_control/KRAS_G12D Z-score 热图（行顺序 C3/C1/C4/C2），右侧 cluster 色条加 GO 与 KEGG 彩色文本。绘图层用 ComplexHeatmap 复刻版式；。

## Application

Present cluster-level expression patterns, marker genes, and pathway annotations in one composite panel.

## Data profile

Synthetic Z-score and pathway tables are bundled as reproducible example inputs for the plotting layer.
