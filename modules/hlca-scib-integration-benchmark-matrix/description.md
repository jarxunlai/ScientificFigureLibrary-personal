# HLCA scIB 整合基准总表

**English title:** HLCA scIB integration benchmark matrix

## Scientific question

在 HLCA 固定肺图谱上，哪些单细胞整合方法和预处理组合能同时校正批次并保留细胞类型结构？

## Description

复刻 Sikkema et al., Nature Medicine 2023 Supplementary Figure 1：在 Human Lung Cell Atlas 固定肺图谱任务上，按 Overall Score 排序比较单细胞整合方法的批次校正与生物学保留。Overall = 0.4 × Batch correction + 0.6 × Bio conservation。计分跟官方 plotSingleTaskRNA.R 完全一致（与 lung_atlas_fixed_summary_scores.csv 的 35 行 Method/Output/Overall Score 最大绝对差 = 0）。Output 图标为 ggplot 矢量重画，不是官方 PNG。未像素级复现期刊排版。版权 ，仅 。

## Application

Compare batch-correction and biological-conservation metrics across integration methods and preprocessing settings.

## Data profile

A newly generated scIB-shaped metrics table used to demonstrate the weighted score display.
