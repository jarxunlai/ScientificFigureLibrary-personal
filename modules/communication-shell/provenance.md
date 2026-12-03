# Provenance and scope

Visual inspiration: https://mp.weixin.qq.com/s?__biz=MzAxMDkxODM1Ng==&mid=2247550763&idx=1&sn=cb468e8ecad0fff9bc2da46f2ed31648&chksm=9b4b4790ac3cce86a0776ba122f66532df4af03093ac5d77204d669df35bf3c2af0656ee765b#rd
Reference label: 生信技能树 · J. Transl. Med. 2024 单源细胞通讯贝壳图

Third-party source images, article text, PDFs, and original tutorial implementations are not distributed or relicensed. The submitted R scripts are clean-room plotting-layer implementations with portable relative input paths and explicit/temporary output handling.

Inputs are independently generated synthetic examples for demonstrating the plotting layer. Upstream analytical workflows were not executed and scientific conclusions were not assessed. Local Library selectors, approval receipts, raw logs, and machine-local paths are excluded.

Visual comparison notes: 参考 J Transl Med (2024) Fig. 7C/F 的 2×2 配对贝壳图布局（左列为 Epi 在 NT/PT 中的外发强度，右列为 Fib 在 PT/MT 中的外发强度）；在 ggplot2 + patchwork 中采用统一圆周 11 细胞节点、一致法向弯曲的半透明二次贝塞尔弧、全局统一边宽标度、径向自分泌环以及防重叠边权重标注实现。

Code: MIT. Synthetic data, generated preview PNG, thumbnail, and documentation: CC BY 4.0. External reference material is outside these licenses.
