# 多模态单细胞基因组覆盖度与顺式调控轨道组合图

Multimodal Single-Cell Genomic Coverage and Cis-Regulatory Track Plot

在目标真核基因位点（chr2: 86,784,500–86,808,500，CD8A）上，不同细胞群体的染色质开放覆盖度、单细胞片段分布、配对基因表达、外显子结构、开放峰及远端顺式调控连接如何逐层对应？

## 应用场景

- 适用于 scATAC-seq 或单细胞多组学（ATAC + RNA）的位点级可视化，在共享精确碱基坐标轴下整合细胞群体信号、单细胞稀疏瓦片、基因模型、Peak 区间与增强子-启动子连接弧。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, patchwork, ragg, scales。

## 输入与执行范围

合成示例输入；6 个运行期 CSV 表：cis_links.csv（4 行×4 列）；coverage_tracks.csv（4010 行×3 列）；fragment_tiles.csv（1992 行×4 列）；gene_annotations.csv（7 行×5 列）；gene_expression.csv（2200 行×2 列）；peaks.csv（8 行×3 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![多模态单细胞基因组覆盖度与顺式调控轨道组合图](preview.png)
