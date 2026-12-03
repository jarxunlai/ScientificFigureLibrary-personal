# 拟时序聚类基因热图与 GO 功能富集联排图

Pseudotime Trajectory Gene Cluster Heatmap with Enriched GO Terms

沿单细胞拟时序轨迹动态变化的差异基因可分为哪些时序表达模块，各模块的代表性基因与富集的 GO 生物学过程分别是什么？

## 应用场景

- 适用于单细胞发育、分化或状态转换轨迹分析的综合摘要展示。左、中、右三列严格等高对齐，同步读取基因模块规模与代表基因、连续拟时序表达动态及对应功能通路。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, ragg。

## 输入与执行范围

合成示例输入；3 个运行期 CSV 表：cluster_meta.csv（3 行×5 列）；expression.csv（19680 行×5 列）；go_terms.csv（11 行×3 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![拟时序聚类基因热图与 GO 功能富集联排图](preview.png)
