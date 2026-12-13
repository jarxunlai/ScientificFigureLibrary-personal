# 通路分组临床免疫组化突变瀑布图（OncoPrint）

**English title:** Pathway-Grouped Clinical OncoPrint with TMB and IHC Annotation Tracks

## Scientific question

肿瘤队列中各信号通路及其驱动基因的体细胞突变谱、样本肿瘤突变负荷（TMB）与临床病理/免疫组化特征如何联合呈现并揭示共现或富集模式？

## Description

肿瘤队列中各信号通路及其驱动基因的体细胞突变谱、样本肿瘤突变负荷（TMB）与临床病理/免疫组化特征如何联合呈现并揭示共现或富集模式？ 适用于肿瘤基因组队列全景展示（Nature Communications 风格），使用纯 ggplot2 + patchwork 在无需 ComplexHeatmap/maftools 依赖下复刻顶部 TMB 堆叠柱图、通路分组突变矩阵（含异型双命中内嵌矩形与加粗通路汇总行）、右侧突变频率与样本数堆叠条图、底部 8 条临床/IHC 注释轨及右侧多区块图例。

## Application

- 适用于肿瘤基因组队列全景展示（Nature Communications 风格），使用纯 ggplot2 + patchwork 在无需 ComplexHeatmap/maftools 依赖下复刻顶部 TMB 堆叠柱图、通路分组突变矩阵（含异型双命中内嵌矩形与加粗通路汇总行）、右侧突变频率与样本数堆叠条图、底部 8 条临床/IHC 注释轨及右侧多区块图例。

## Data profile

合成示例输入；4 个运行期 CSV 表：genes.csv（46 行×3 列）；samples.csv（120 行×9 列）；tmb.csv（744 行×3 列）；variants.csv（451 行×3 列）
