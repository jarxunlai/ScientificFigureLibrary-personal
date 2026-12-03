# Kaplan-Meier 生存曲线与在险人数风险表

Kaplan-Meier survival curve with aligned risk table

不同处理或风险分层组在随访时间轴上的生存概率差异及各时间点在险样本量如何同步呈现？

## 应用场景

- 临床预后队列、治疗方案疗效比较与时间-事件分析的标准主图；同步展示 KM 阶梯曲线、95% 置信区间带、删失刻度、中位生存虚线、Log-rank P 值及对齐的底部风险表。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：ggplot2, patchwork, ragg, survival, survminer。

## 输入与执行范围

合成示例输入；1 个运行期 CSV 表：failure-times.csv（225 行×4 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![Kaplan-Meier 生存曲线与在险人数风险表](preview.png)
