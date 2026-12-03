# 通路分组临床免疫组化突变瀑布图（OncoPrint）

Pathway-Grouped Clinical OncoPrint with TMB and IHC Annotation Tracks

肿瘤队列中各信号通路及其驱动基因的体细胞突变谱、样本肿瘤突变负荷（TMB）与临床病理/免疫组化特征如何联合呈现并揭示共现或富集模式？

## 应用场景

- 适用于肿瘤基因组队列全景展示（Nature Communications 风格），使用纯 ggplot2 + patchwork 在无需 ComplexHeatmap/maftools 依赖下复刻顶部 TMB 堆叠柱图、通路分组突变矩阵（含异型双命中内嵌矩形与加粗通路汇总行）、右侧突变频率与样本数堆叠条图、底部 8 条临床/IHC 注释轨及右侧多区块图例。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, patchwork, ragg, tidyr。

## 输入与执行范围

合成示例输入；4 个运行期 CSV 表：genes.csv（46 行×3 列）；samples.csv（120 行×9 列）；tmb.csv（744 行×3 列）；variants.csv（451 行×3 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![通路分组临床免疫组化突变瀑布图（OncoPrint）](preview.png)
