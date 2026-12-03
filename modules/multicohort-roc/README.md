# 多队列与多区域 ROC 判别性能对比图

Multi-Cohort and Multi-Region ROC Performance Comparison

二分类模型在不同数据集划分（Train / Test / Validation）以及不同外部验证区域（Region A / B / C）中是否保持一致的高区分度与分类准确率？

## 应用场景

- 适用于机器学习分类器、生物标志物评分或预测模型的跨划分与跨中心性能展示。双正方形面板并列呈现内部划分与外部区域验证结果，图内色标一致的 AUC 与 Accuracy 指标便于直观对照。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, pROC, patchwork, ragg。

## 输入与执行范围

合成示例输入；1 个运行期 CSV 表：scores.csv（324 行×6 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![多队列与多区域 ROC 判别性能对比图](preview.png)
