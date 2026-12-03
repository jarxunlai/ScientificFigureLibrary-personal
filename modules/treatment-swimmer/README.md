# 带基线注释矩阵的多线治疗临床泳道图（Swimmer Plot）

Multi-Line Treatment Swimmer Plot with Baseline Clinical Annotation Matrix

在多线序贯治疗队列中，每位患者的治疗持续时间、中间桥接方案、最佳疗效、停药原因及持续治疗状态如何与其基线临床和分子亚型特征对齐展示？

## 应用场景

- 适用于肿瘤临床试验及真实世界多线治疗随访可视化（Nature 风格），使用纯 ggplot2 + patchwork 将左侧 5 列离散方格注释矩阵与右侧多线时间轴泳道图逐行对齐，并集成右上角三区块泳道图例与底部五区块基线注释图例。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, patchwork, ragg, tidyr。

## 输入与执行范围

合成示例输入；3 个运行期 CSV 表：events.csv（123 行×4 列）；patients.csv（36 行×6 列）；segments.csv（119 行×4 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![带基线注释矩阵的多线治疗临床泳道图（Swimmer Plot）](preview.png)
