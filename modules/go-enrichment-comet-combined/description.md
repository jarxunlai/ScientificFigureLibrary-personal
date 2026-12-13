# 单细胞GO富集彗星图（多群叠加与按群分面双模式）

**English title:** Single-Cell GO Enrichment Comet Plot (Overlay and Faceted Modes)

## Scientific question

多个肺细胞类型是否共享同一套 GO 生物学过程？

## Description

用渐变彗星尾长与线宽编码 -log10(pvalue)、圆形彗星头内数字标注基因数 Count，在同一脚本内同时提供多细胞亚群同轴叠加对比版（overlay）与按细胞亚群独立分面版（facet_wrap）。

## Application

Compare enrichment strength and contributing-gene counts for several cell clusters on a shared axis.

## Data profile

A fully synthetic long table with Cluster, Description, Count, pvalue, and -log10(p) fields.
