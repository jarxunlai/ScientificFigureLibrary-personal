# 限制性立方样条 Cox 回归曲线

Restricted Cubic Spline for Adjusted Hazard Ratios

调整试片制备工艺后，连续暴露评分与随访失效率的关联有多陡，在哪些评分范围内估计更精确？

## 应用场景

- 展示连续变量在生存模型中的调整后关联，适用于希望保留暴露梯度又允许非线性变化的场景。读者可在指定参照值下比较不同评分的 HR，并同时查看点态置信区间。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：ggplot2, ragg。

## 输入与执行范围

合成示例输入；2 个运行期 CSV 表：spline-curve.csv（242 行×5 列）；spline-knots.csv（4 行×2 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![限制性立方样条 Cox 回归曲线](preview.png)
