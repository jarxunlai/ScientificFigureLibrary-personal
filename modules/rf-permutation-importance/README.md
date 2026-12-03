# 随机森林置换特征重要性与拟合评估双面板图

Random Forest Permutation Importance and Observed-vs-Predicted Fit

在预测土壤多样性指数的随机森林回归模型中，哪些环境变量具有统计显著的置换重要性，且模型在训练集与测试集上的预测拟合表现如何？

## 应用场景

- 适用于生态学、环境科学或常规回归建模场景，左侧快速排序并标出各预测因子的 %IncMSE 与置换检验显著性，右侧同步验证模型在训练集与测试集上的一致性、线性拟合和误差水平。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, patchwork, ragg。

## 输入与执行范围

合成示例输入；2 个运行期 CSV 表：rf_importance.csv（9 行×4 列）；rf_predictions.csv（170 行×4 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![随机森林置换特征重要性与拟合评估双面板图](preview.png)
