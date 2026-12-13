# 配对箱线散点与贝塞尔个体连线图

**English title:** Paired Boxplot with Jittered Points and Bezier Subject Lines

## Scientific question

配对测量的个体变化如何读出？

## Description

在配对前后（Baseline vs Treated / 0M vs 3M）箱线与散点分布上叠加每名个体的平滑三次贝塞尔轨迹连线及配对 Wilcoxon 检验 P 值，直观呈现组水平分布偏移与个体响应方向一致性。

## Application

展示配对箱线与个体连线。

- 作为该图类型的 R 代码与布局参考。
- 在确认前不作为论文结果或上游分析复现。

## Data profile

脚本内 rnorm 模拟的配对处理，无外部文件。
