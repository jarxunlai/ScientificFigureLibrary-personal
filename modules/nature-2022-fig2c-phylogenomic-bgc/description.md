# 海洋微生物 BGC 的系统发育分布

**English title:** Nature 2022 fig2c phylogenomic bgc

## Scientific question

海洋微生物 BGC potential 在 bacterial/archaeal phylogeny 上如何分布？哪些此前未充分研究的 host lineages 是 BGC-rich？

## Description

独立 Local Published 条目：Paoli et al. Nature 2022 Fig.2c。包括最终同心 GTDB bacteria/archaea preview、canonical organized.R、prepare-layout.R、真实 tree/layout tables、作者原始 Fig.2C scripts、AUTHOR_LICENSE、输入/布局/stack checks、说明/来源/schema/readme。 适用场景：已有 genome-resolved BGC annotation 和 GTDB placement，需要定位 BGC-rich host lineage、比较 MAG/SAG/REF phylogenomic coverage、选择天然产物/酶学验证对象时使用。保持同一 selected genome 的六类 BGC counts，不组合不同 genome 的类别最大值；4个无法落到原树的后续 species cluster 单独列示。 范围仅 panel c。GTDB/OMD 数据与作者代码真实取得，collapse/color/category helper 适配实现已披露；不宣称像素级原图、GTDB-Tk或上游重建重跑。canonical renderer要求项目根目录/gallery布局；不收录 broken example.R、旧 trial outputs 或环境文件。

## Application

未单独记录。此历史模板尚未提供独立应用场景。

## Data profile

直接绘图输入 tree-segments.csv、tree-wedges.csv、bgc-radial-bins.csv、taxonomy-labels.csv、unplaced-species.csv；上游参考含GTDB trees、species summary、membership、prepare-layout.R。
