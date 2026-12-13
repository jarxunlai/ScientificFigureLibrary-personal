# Science风格Mantel网络相关热图

**English title:** Science-style Mantel network correlation heatmap

## Scientific question

三组组成矩阵与环境因子之间的 Mantel 相关，如何叠在环境因子两两 Pearson 相关三角上？

## Description

按科研绘图酱 2026-04-01 文中的 linkET 作者代码绘制：qcorrplot(correlate(varechem), type="lower") + geom_square + geom_mark + geom_couple。数据使用 vegan::varespec / varechem，因作者 ./dataset/ 未随文提供。

## Application

Relate environmental variables to grouped composition blocks with a compact network overlay.

## Data profile

Two synthetic numeric tables: a composition matrix and an environmental-variable matrix.
