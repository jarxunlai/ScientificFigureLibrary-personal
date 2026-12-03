# Provenance and scope

Visual inspiration: http://mp.weixin.qq.com/s?__biz=MzAxMDkxODM1Ng==&mid=2247552839&idx=1&sn=10c65712e67a395b873429c7cecf9680
Reference label: 生信技能树 · Nature 2024 Fig. 2d 多通路 GSEA

Third-party source images, article text, PDFs, and original tutorial implementations are not distributed or relicensed. The submitted R scripts are clean-room plotting-layer implementations with portable relative input paths and explicit/temporary output handling.

Inputs are independently generated synthetic examples for demonstrating the plotting layer. Upstream analytical workflows were not executed and scientific conclusions were not assessed. Local Library selectors, approval receipts, raw logs, and machine-local paths are excluded.

Visual comparison notes: 忠实复刻参考图（Nature 2024 Fig. 2d）的核心结构：4 条配色一致的运行富集曲线（mTORC1 signalling 绿、G2M checkpoint 天蓝、TNF signalling through NF-κB 橙、Cell cycle 黑）共用 Enrichment score（−0.5 至 1.0）纵轴与 y = 0 参考线；下方沿 Rank（0 至 8,000 千分位格式）叠加 4 条同色基因命中条形码轨道并保留连续 L 型黑色坐标轴；右侧以正方形色块加左对齐结构化卡片展示通路名称、NES、P 值及基因数。未添加原论文局部子图字母 d，以便作为独立可复用模板使用。

Code: MIT. Synthetic data, generated preview PNG, thumbnail, and documentation: CC BY 4.0. External reference material is outside these licenses.
