# 全球采样地图与 Whittaker 生物群系图

Global Sampling Map and Whittaker Biome Diagram

南北半球的采样站点分布在哪里，在年均温与年降水构成的气候空间中覆盖哪些主要生物群系？

## 应用场景

- 适用于跨半球的生态采样设计，以及比较两组站点在地理覆盖和气候梯度上的异同。地图呈现站点位置，温度—降水面板显示同一批站点相对九类示意群系的位置。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：ggplot2, patchwork, ragg。

## 输入与执行范围

合成示例输入；3 个运行期 CSV 表：biome-vertices.csv（95 行×3 列）；sampling-sites.csv（126 行×6 列）；world-vertices.csv（99338 行×3 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![全球采样地图与 Whittaker 生物群系图](preview.png)
