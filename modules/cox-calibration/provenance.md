# Provenance and scope

Visual inspiration: https://mp.weixin.qq.com/s?__biz=MzUzOTQzNzU0NA==&mid=2247503615&idx=1&sn=09e59eb8dd07a6b67a6a7747796df089&chksm=facafe78cdbd776e81025a126b2ef6823760e283fab15936e155d9bf6a9b176f5df5446f014b#rd
Reference label: 医学和生信笔记 · Cox 回归训练集/外部验证集校准曲线

Third-party source images, article text, PDFs, and original tutorial implementations are not distributed or relicensed. The submitted R scripts are clean-room plotting-layer implementations with portable relative input paths and explicit/temporary output handling.

Inputs are independently generated synthetic examples for demonstrating the plotting layer. Upstream analytical workflows were not executed and scientific conclusions were not assessed. Local Library selectors, approval receipts, raw logs, and machine-local paths are excluded.

Visual comparison notes: 原教程的 rms 定制训练图以预测和观察生存概率为横纵轴，使用番茄红点线、蓝色误差条、完整黑色边框和浅灰点状 1:1 线，另有分开的测试图和以事件风险为尺度的 riskRegression 示例。本图沿用定制训练图的生存概率与编码，将训练表观曲线和模拟独立验证曲线排为共用等比例坐标的双面板。折线连接五个分组，训练集未作 bootstrap 乐观偏差校正。验证批次的模拟基准失效率更高，用于展示曲线可能偏到 1:1 线下方。图形对照依据教程正文与代码。

Code: MIT. Synthetic data, generated preview PNG, thumbnail, and documentation: CC BY 4.0. External reference material is outside these licenses.
