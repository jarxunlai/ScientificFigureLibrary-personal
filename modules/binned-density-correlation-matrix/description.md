# 密度与核密度散点相关矩阵（分箱与KDE双模式）

**English title:** Binned and KDE Density Correlation Matrix

## Scientific question

多个核小体扰动指标的相关强度与二维分布形状是否一致？

## Description

上三角以颜色和粗体数值展示 Spearman 相关系数（支持彩虹与红系双调色板），对角线标注公式变量名，下三角通过 lower_modes 参数一键切换二维分箱密度（bin2d）或二维高斯核密度（MASS::kde2d）。

## Application

- 大规模多变量测量中，用密度避免散点覆盖。
- 比较相似的整体相关值背后是否存在不同分布形状。

## Data profile

合成示例输入；1个运行期输入表。nucleosome_features.csv：9000行×7列
