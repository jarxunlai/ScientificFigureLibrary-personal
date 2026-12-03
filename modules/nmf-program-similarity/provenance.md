# Provenance and scope

Visual inspiration: http://mp.weixin.qq.com/s?__biz=MzAxMDkxODM1Ng==&mid=2247556510&idx=1&sn=0816bce7d5bc8e05101a99bc27fbf24a
Reference label: 生信技能树 · Nature 2023 Gavish et al. Fig. 2a NMF 表达程序相似性热图

Third-party source images, article text, PDFs, and original tutorial implementations are not distributed or relicensed. The submitted R scripts are clean-room plotting-layer implementations with portable relative input paths and explicit/temporary output handling.

Inputs are independently generated synthetic examples for demonstrating the plotting layer. Upstream analytical workflows were not executed and scientific conclusions were not assessed. Local Library selectors, approval receipts, raw logs, and machine-local paths are excluded.

Visual comparison notes: 忠实复刻参考图（Gavish et al., Nature 2023 Fig. 2a）的视觉结构与布局：左侧正方形高密度对称热图采用白底至浅奶油黄—暖杏—珊瑚粉—梅红紫—深靛紫的反转 magma 色带与右上侧 Similarity (Jaccard index) 色标（5–25）；对角线精确嵌套红色单 MP 虚线框、蓝色 Lineage 子类虚线框与黑色功能超类虚线框；通过编号 1–11 黑色圆形徽标及正交折线引线标注全部超类，底部标示 NMF programs (n = 300) 与 *Unassigned (MP38–41)；竖线右侧排版三栏 MP functional annotations 功能注释目录。未添加原论文子图字母 a，以便作为独立可复用模板使用。

Code: MIT. Synthetic data, generated preview PNG, thumbnail, and documentation: CC BY 4.0. External reference material is outside these licenses.
