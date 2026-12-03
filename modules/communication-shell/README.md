# 单源细胞传出通讯贝壳图配对比较

Paired Single-Sender Cell-Cell Communication Shell Diagrams

在正常组织、原发灶与转移灶等不同微环境状态下，单一关键细胞亚群（如上皮细胞 Epi 或成纤维细胞 Fib）向其他所有细胞亚群发出的信号强度分布如何变化？

## 应用场景

- 适用于单细胞细胞通讯（如 CellChat）中聚焦某一发送细胞亚群的跨条件对比展示，通过固定圆周节点布局、发送者同色半透明弧线、边宽映射强度与边上数值标注，直观呈现外发信号的扩张与强化格局。

## 运行

```text
Rscript --vanilla code/organized.R <output-directory>
```

在已安装所需依赖的 R 环境中运行；脚本不会安装包、访问网络或运行上游生信分析。输入从本模块根目录相对读取，输出写入第一个参数指定的目录（省略时写入 R 会话临时目录）。

依赖：dplyr, ggplot2, patchwork, ragg, readr。

## 输入与执行范围

合成示例输入；3 个运行期 CSV 表：edges.csv（33 行×4 列）；nodes.csv（11 行×4 列）；panels.csv（4 行×7 列）。完整列名与行数见 `data_schema.yml`。公开版已使用本模块内合成示例实际运行并通过视觉检查；不代表原研究数据或科学结论。

## 预览图

![单源细胞传出通讯贝壳图配对比较](preview.png)
