# Provenance and scope

Visual inspiration: http://mp.weixin.qq.com/s?__biz=MzAxMDkxODM1Ng==&mid=2247550178&idx=1&sn=cb6e64cb4ef19ec076ca9636f95602f9
Reference label: 生信技能树 · Mol. Ther. 2023 Fig. 5G 配受体互作气泡图

Third-party source images, article text, PDFs, and original tutorial implementations are not distributed or relicensed. The submitted R scripts are clean-room plotting-layer implementations with portable relative input paths and explicit/temporary output handling.

Inputs are independently generated synthetic examples for demonstrating the plotting layer. Upstream analytical workflows were not executed and scientific conclusions were not assessed. Local Library selectors, approval receipts, raw logs, and machine-local paths are excluded.

Visual comparison notes: 参考 Mol Ther (2023) Fig. 5G 的白底浅灰网格黑边框气泡矩阵布局；包含底部 62° 倾斜的 12 组 sender.receiver 细胞对、右侧 11 组配体-受体对（暗砖红高亮重点对、中性灰区分非重点对）、黑边发散色气泡（Scaled exp 蓝-黄-红 -1.5 至 2；面积映射 -log10(pvalue + 1e-05) 0 至 5）以及紧贴右下角空白区排布的竖排标题双图例（已修正原图色标标题拼写为 Scaled exp）。

Code: MIT. Synthetic data, generated preview PNG, thumbnail, and documentation: CC BY 4.0. External reference material is outside these licenses.
