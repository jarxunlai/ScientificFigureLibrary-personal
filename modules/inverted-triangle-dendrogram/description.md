# 倒三角相关性热图与顶部聚类树

**English title:** Inverted Triangular Correlation Heatmap with Dendrogram

## Scientific question

变量是否形成相近的共变模块，模块边界如何与分类对应？

## Description

哪些基因、代谢物或表型变量形成稳定的共变模块？将相关矩阵上三角以 45° 菱形单元旋转为倒三角热图，顶部严格对齐层次聚类树（dendrogram），两侧斜边标注变量名称与分组色点。

## Application

- 展示共表达、代谢物或生理指标的模块化相关结构。
- 用较紧凑的倒三角版式保留树与变量名称，供后续人工拼版。

## Data profile

合成示例输入；2个运行期输入表。abundance.csv：90行×27列；groups.csv：26行×2列
