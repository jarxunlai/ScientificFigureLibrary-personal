# NMF 转录程序 Jaccard 相似性热图与元程序功能注释目录

NMF Transcriptional Program Jaccard Similarity Heatmap with Meta-Program Directory

在跨样本大规模非负矩阵分解（NMF）识别出的数百至数千个基因程序中，如何通过成对 Jaccard 相似性聚类揭示保守元程序（Meta-programs）、功能超类层级结构及其系统功能注释？

## 应用场景

- 适用于单细胞转录组泛癌或跨组织异质性分析，集中呈现对称程序相似性矩阵、嵌套虚线聚类边界（元程序、谱系子类与功能超类）、编号引线标注及右侧多栏功能注释索引表。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, ragg, readr, viridisLite。

## 输入与执行范围

合成示例输入；6 个运行期 CSV 表：group_blocks.csv（13 行×6 列）；jaccard_similarity_matrix.csv（300 行×301 列）；mp_annotations.csv（56 行×4 列）；mp_blocks.csv（37 行×8 列）；program_metadata.csv（300 行×7 列）；sublineage_blocks.csv（3 行×3 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![NMF 转录程序 Jaccard 相似性热图与元程序功能注释目录](preview.png)
