# 单细胞标记基因计数与 GO 富集对照图

Cell-Type Marker Counts and GO Enrichment

各细胞状态能识别到多少标记基因，其代表性 GO 主题和富集显著性如何对应？

## 应用场景

- 用于单细胞图谱的亚群摘要。可逐行并读细胞类型的标记基因数量和一个代表性 GO 条目，也可横向比较各行的数量或显著性。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：ggplot2, patchwork, ragg。

## 输入与执行范围

合成示例输入；1 个运行期 CSV 表：marker_go.csv（17 行×5 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![单细胞标记基因计数与 GO 富集对照图](preview.png)
