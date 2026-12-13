# 癌症转移生存甘特条

**English title:** Gantt survival bars

## Scientific question

四种癌的原发灶与各转移灶在 40 个月总生存曲线下面积如何分布，哪些转移部位样本很少？

## Description

用水平甘特条比较前列腺癌、肺癌、结肠癌、乳腺癌的原发灶与骨/肺/脑/肝转移在 40 个月随访下的总生存 Kaplan–Meier 曲线下面积。色块宽度表示区间、空心圆表示均值、右侧标出转移类型与样本数。示例表来自 KS 课程包 test_data.csv，不是原文生存分析复现。

## Application

-已经按癌种×转移部位汇总好生存曲线下面积或类似区间时，用甘特条把原发与各转移排在同一癌种行内。
-需要同时展示区间、中心值和样本量时，用色块宽度表示区间、圆点表示均值。
-不适合：还只有原始生存时间表、没有汇总区间；或要把 KM 曲线本身画出来。

## Data profile

20 行，癌种×转移类型。列 CancerType, low, high, metastasis, number。
