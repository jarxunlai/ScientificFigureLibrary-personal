# 带基线注释矩阵的多线治疗临床泳道图（Swimmer Plot）

**English title:** Multi-Line Treatment Swimmer Plot with Baseline Clinical Annotation Matrix

## Scientific question

在多线序贯治疗队列中，每位患者的治疗持续时间、中间桥接方案、最佳疗效、停药原因及持续治疗状态如何与其基线临床和分子亚型特征对齐展示？

## Description

在多线序贯治疗队列中，每位患者的治疗持续时间、中间桥接方案、最佳疗效、停药原因及持续治疗状态如何与其基线临床和分子亚型特征对齐展示？ 适用于肿瘤临床试验及真实世界多线治疗随访可视化（Nature 风格），使用纯 ggplot2 + patchwork 将左侧 5 列离散方格注释矩阵与右侧多线时间轴泳道图逐行对齐，并集成右上角三区块泳道图例与底部五区块基线注释图例。

## Application

- 适用于肿瘤临床试验及真实世界多线治疗随访可视化（Nature 风格），使用纯 ggplot2 + patchwork 将左侧 5 列离散方格注释矩阵与右侧多线时间轴泳道图逐行对齐，并集成右上角三区块泳道图例与底部五区块基线注释图例。

## Data profile

合成示例输入；3 个运行期 CSV 表：events.csv（123 行×4 列）；patients.csv（36 行×6 列）；segments.csv（119 行×4 列）
