# 全局 SHAP 特征重要性蜂群与均值条组合图

Global SHAP Feature Importance Beeswarm and Mean-Bar Plot

在连续临床生物标志物风险预测模型中，各特征对输出预测的全局平均绝对贡献（mean(|SHAP|)）有多大，且高/低特征值分别将预测推向正向还是负向？

## 应用场景

- 适用于表格型机器学习模型（如 XGBoost、LightGBM、随机森林）的全局可解释性展示，同时呈现特征重要度排序、平均绝对 SHAP 数值、单样本归因分布及特征高低值的方向性效应。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggbeeswarm, ggplot2, ragg, viridisLite。

## 输入与执行范围

合成示例输入；1 个运行期 CSV 表：shap_values.csv（1280 行×4 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![全局 SHAP 特征重要性蜂群与均值条组合图](preview.png)
