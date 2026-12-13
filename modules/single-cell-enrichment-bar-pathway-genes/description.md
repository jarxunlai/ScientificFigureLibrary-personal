# 单细胞富集分析条形图（通路+基因）

**English title:** Single-cell enrichment bar plot with pathways and genes

## Description

Reusable R plot template for comparing top enriched pathways across selected cell clusters. The plotting layer consumes a long-form enrichment table and draws vertically stacked cluster blocks with horizontal bars for -log10(raw p-value), direct pathway labels, italic contributing-gene labels, and direct cluster labels. The bundled preview was rendered from 10 rows of synthetic data in a locked Pixi environment and passed visual QA. The PBMC-SCA marker-to-enrichment scaffold was not executed and this entry does not reproduce the referenced paper's data or analysis.

## Application

Compare top enriched pathways across selected cell clusters with direct labels.

## Data profile

A long-form enrichment table with Cluster, Description, pvalue, geneID, and optional enrichment fields.
