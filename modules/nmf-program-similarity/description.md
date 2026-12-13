# NMF 转录程序 Jaccard 相似性热图与元程序功能注释目录

**English title:** NMF Transcriptional Program Jaccard Similarity Heatmap with Meta-Program Directory

## Scientific question

在跨样本大规模非负矩阵分解（NMF）识别出的数百至数千个基因程序中，如何通过成对 Jaccard 相似性聚类揭示保守元程序（Meta-programs）、功能超类层级结构及其系统功能注释？

## Description

在跨样本大规模非负矩阵分解（NMF）识别出的数百至数千个基因程序中，如何通过成对 Jaccard 相似性聚类揭示保守元程序（Meta-programs）、功能超类层级结构及其系统功能注释？ 适用于单细胞转录组泛癌或跨组织异质性分析，集中呈现对称程序相似性矩阵、嵌套虚线聚类边界（元程序、谱系子类与功能超类）、编号引线标注及右侧多栏功能注释索引表。

## Application

- 适用于单细胞转录组泛癌或跨组织异质性分析，集中呈现对称程序相似性矩阵、嵌套虚线聚类边界（元程序、谱系子类与功能超类）、编号引线标注及右侧多栏功能注释索引表。

## Data profile

合成示例输入；6 个运行期 CSV 表：group_blocks.csv（13 行×6 列）；jaccard_similarity_matrix.csv（300 行×301 列）；mp_annotations.csv（56 行×4 列）；mp_blocks.csv（37 行×8 列）；program_metadata.csv（300 行×7 列）；sublineage_blocks.csv（3 行×3 列）
