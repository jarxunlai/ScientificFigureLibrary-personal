# 双队列上下三角相关性聚类热图

**English title:** Dual-Cohort Triangular Clustered Correlation Heatmap

## Scientific question

两个队列中细胞状态之间的相关结构是否一致？

## Description

两个独立队列或处理组的特征相关结构有哪些一致性与差异？在同一正方形矩阵中用两套独立调色板分别展示上三角（外部队列）与下三角（内部队列）相关性，对角线留白，顶部和底部配对称聚类树对照共同排序。

## Application

- 比较发现队列和验证队列的状态相关结构。
- 检查相同细胞类型标签在不同样本集合中是否形成类似模块。

## Data profile

合成示例输入；2个运行期输入表。cohort_GEO.csv：80行×23列；cohort_inhouse.csv：80行×23列
