# Provenance and scope

Visual inspiration: https://mp.weixin.qq.com/s/7vz8pFba8s5dqxOLqHqxKg
Reference label: 医学和生信笔记 · R 语言限制性立方样条（RCS）剂量反应曲线

Third-party source images, article text, PDFs, and original tutorial implementations are not distributed or relicensed. The submitted R scripts are clean-room plotting-layer implementations with portable relative input paths and explicit/temporary output handling.

Inputs are independently generated synthetic examples for demonstrating the plotting layer. Upstream analytical workflows were not executed and scientific conclusions were not assessed. Local Library selectors, approval receipts, raw logs, and machine-local paths are excluded.

Visual comparison notes: 对应教程 Cox 部分最后一幅图的线性 HR 轴、经典主题、灰色置信带、蓝色水平虚线 HR=1 和红色垂直虚线。原图以年龄为横轴、按性别调整，给出的曲线低端略下探，中段穿过 1，较高年龄端上升。本图以合成暴露评分为横轴，调整制备工艺，并保留低端较平缓、过参照后上升的走向。图注标出四个节点，对照依据原文代码及预测表。

Code: MIT. Synthetic data, generated preview PNG, thumbnail, and documentation: CC BY 4.0. External reference material is outside these licenses.
