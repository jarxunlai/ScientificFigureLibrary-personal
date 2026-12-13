# 分半箱线抖动散点图

**English title:** Half-Boxplot with Half-Side Jittered Points

## Scientific question

组分布与个体点如何同时读出？

## Description

在同一分类坐标左侧绘制真实分半箱线（上下须端帽、Q1–Q3 半箱体、中位线与离群点），右侧并排绘制按亚组着色的半侧抖动散点；纯 ggplot2 原生几何层实现，无需 gghalves 即可完全兼容 ggplot2 4.x。

## Application

展示分半箱线与抖动点。

- 作为该图类型的 R 代码与布局参考。
- 在确认前不作为论文结果或上游分析复现。

## Data profile

脚本内 rnorm 模拟的分组值，无外部文件。
