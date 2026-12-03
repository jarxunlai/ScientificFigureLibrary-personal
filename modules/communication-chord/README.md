# 多条件分面细胞通讯半圆弦图矩阵

Multi-Condition Faceted Cell-Cell Communication Chord Matrix

在不同代谢或纤维化刺激条件下，各类关键细胞亚群的增强型与减弱型细胞间通讯网络如何发生重塑？

## 应用场景

- 适用于单细胞转录组多条件对照的细胞通讯差异比较，集中呈现多处理组、正负调控方向与多个核心细胞亚群的双向配体-受体通讯强度格局。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, ragg, readr。

## 输入与执行范围

合成示例输入；3 个运行期 CSV 表：chord_links.csv（753 行×8 列）；focal_cells.csv（5 行×3 列）；treatments.csv（3 行×3 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![多条件分面细胞通讯半圆弦图矩阵](preview.png)
