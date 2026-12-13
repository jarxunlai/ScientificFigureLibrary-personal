# 全局 SHAP 特征重要性蜂群与均值条组合图

**English title:** Global SHAP Feature Importance Beeswarm and Mean-Bar Plot

## Scientific question

在连续临床生物标志物风险预测模型中，各特征对输出预测的全局平均绝对贡献（mean(|SHAP|)）有多大，且高/低特征值分别将预测推向正向还是负向？

## Description

在连续临床生物标志物风险预测模型中，各特征对输出预测的全局平均绝对贡献（mean(|SHAP|)）有多大，且高/低特征值分别将预测推向正向还是负向？ 适用于表格型机器学习模型（如 XGBoost、LightGBM、随机森林）的全局可解释性展示，同时呈现特征重要度排序、平均绝对 SHAP 数值、单样本归因分布及特征高低值的方向性效应。

## Application

- 适用于表格型机器学习模型（如 XGBoost、LightGBM、随机森林）的全局可解释性展示，同时呈现特征重要度排序、平均绝对 SHAP 数值、单样本归因分布及特征高低值的方向性效应。

## Data profile

合成示例输入；1 个运行期 CSV 表：shap_values.csv（1280 行×4 列）
