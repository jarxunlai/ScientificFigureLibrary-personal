# 多细胞类型与多处理条件极坐标通路富集玫瑰图

Multi-Cell-Type Polar Pathway Enrichment Rose Diagrams

三种肝脏相关细胞类型（AH-like、Hepatic stellate cell-like、Ductal cell-like）在三种处理条件（OA、PA、TGF-β1）下分别富集了哪些代表性信号通路，其显著性强度有何差异？

## 应用场景

- 适用于同时比较多个细胞亚群与多种干预条件下通路富集显著性（-log10(p-adj.)）的高信息密度展示。三扇区递增玫瑰结构结合无交叉折线引导标注，便于在横向紧凑版面中快速读取各处理的核心通路。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, ragg。

## 输入与执行范围

合成示例输入；1 个运行期 CSV 表：enrichment_rose.csv（95 行×6 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![多细胞类型与多处理条件极坐标通路富集玫瑰图](preview.png)
