# 随机森林置换特征重要性与拟合评估双面板图

**English title:** Random Forest Permutation Importance and Observed-vs-Predicted Fit

## Scientific question

在预测土壤多样性指数的随机森林回归模型中，哪些环境变量具有统计显著的置换重要性，且模型在训练集与测试集上的预测拟合表现如何？

## Description

在预测土壤多样性指数的随机森林回归模型中，哪些环境变量具有统计显著的置换重要性，且模型在训练集与测试集上的预测拟合表现如何？ 适用于生态学、环境科学或常规回归建模场景，左侧快速排序并标出各预测因子的 %IncMSE 与置换检验显著性，右侧同步验证模型在训练集与测试集上的一致性、线性拟合和误差水平。

## Application

- 适用于生态学、环境科学或常规回归建模场景，左侧快速排序并标出各预测因子的 %IncMSE 与置换检验显著性，右侧同步验证模型在训练集与测试集上的一致性、线性拟合和误差水平。

## Data profile

合成示例输入；2 个运行期 CSV 表：rf_importance.csv（9 行×4 列）；rf_predictions.csv（170 行×4 列）
