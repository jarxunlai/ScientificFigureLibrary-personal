# 细胞通讯配体-受体互作气泡矩阵图

Ligand-Receptor Cell-Cell Interaction Bubble Matrix

在不同细胞发送-接收配对之间，关键配体-受体轴的标准化表达强度与统计显著性如何分布并区分双向信号方向？

## 应用场景

- 适用于单细胞转录组细胞通讯（如 CellPhoneDB、CellChat）的配体-受体对精细展示，通过双变量气泡编码同时比较均值/标准化表达量（发散色标）与显著性（气泡面积），并用右侧行标签着色高亮关键通路。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, ragg, readr, scales。

## 输入与执行范围

合成示例输入；2 个运行期 CSV 表：dotplot_matrix.csv（132 行×7 列）；lr_pairs.csv（11 行×3 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![细胞通讯配体-受体互作气泡矩阵图](preview.png)
