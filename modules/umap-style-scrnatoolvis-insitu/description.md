# 簇内直接标注UMAP

**English title:** In-situ labelled UMAP

## Scientific question

各细胞类型在 UMAP 上如何分布，且能否在簇内直接读出名称？

## Description

在 UMAP 簇上直接写细胞类型名，角落坐标轴。原文 scRNAtoolVis::clusterCornerAxes；整理版用 ggplot 点 + 簇内标签 + 角落箭头轴近似。这只证明绘图层可执行，不是 UMAP.Rdata / 降维复现。

## Application

Place cell-type names in the embedding while retaining a small coordinate cue.

## Data profile

Synthetic cell-level UMAP coordinates and cell-type labels.
