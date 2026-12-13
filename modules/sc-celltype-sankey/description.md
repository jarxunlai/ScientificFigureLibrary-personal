# 细胞类型到分组桑基图

**English title:** Cell type to group Sankey

## Scientific question

各细胞类型如何流向 Control 与 HF？

## Description

左侧细胞类型节点按类型着色，右侧 HF/控制分组节点着色，带 celltype 与 group 图例。原文使用 scop::CellStatPlot；整理版用 ggforce 平行集近似。这只证明绘图层可执行，。

## Application

Show aggregate flows from cell types to experimental groups with parallel-set ribbons.

## Data profile

A sample-level long table with Sample_ID, Group, celltype, and n. All distributed values are newly generated synthetic examples.
