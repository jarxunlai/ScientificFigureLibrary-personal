# RDA 约束排序三序图与环境因子拟合条形图

RDA Triplots with Environmental Fit Bars

不同植被恢复年限的样方在群落组成上如何分布，哪些土壤梯度与这种排序关联较强，简化模型能否保留主要分布格局？

## 应用场景

- 适用于比较恢复样地或生态处理的群落组成与环境梯度，也可用同一张图对照全模型和少变量模型的样方分布、物种向量及环境拟合强度。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：ggplot2, ggrepel, patchwork, ragg。

## 输入与执行范围

合成示例输入；8 个运行期 CSV 表：abundance.csv（50 行×8 列）；environment-fit.csv（16 行×4 列）；environment-vectors.csv（11 行×4 列）；environment.csv（50 行×9 列）；model-summary.csv（2 行×6 列）；site-groups.csv（50 行×2 列）；site-scores.csv（100 行×5 列）；species-scores.csv（14 行×4 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![RDA 约束排序三序图与环境因子拟合条形图](preview.png)
