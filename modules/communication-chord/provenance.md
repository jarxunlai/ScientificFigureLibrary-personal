# Provenance and scope

Visual inspiration: http://mp.weixin.qq.com/s?__biz=MzAxMDkxODM1Ng==&mid=2247555243&idx=1&sn=7b6005b21f41b994025387015247e24b
Reference label: 生信技能树 · EMBO J. 2023 Fig. 5D 多条件细胞通讯半圆弦图

Third-party source images, article text, PDFs, and original tutorial implementations are not distributed or relicensed. The submitted R scripts are clean-room plotting-layer implementations with portable relative input paths and explicit/temporary output handling.

Inputs are independently generated synthetic examples for demonstrating the plotting layer. Upstream analytical workflows were not executed and scientific conclusions were not assessed. Local Library selectors, approval receipts, raw logs, and machine-local paths are excluded.

Visual comparison notes: 参考 EMBO J. (2023) Fig. 5D 的 3 处理块（OA、PA、TGF-β1）× 2 调控行（Enforced、Reduced）× 5 焦细胞列（AH、CHOLs、HSCs、FIBs、SMCs）半圆弦图矩阵布局；使用纯 ggplot2 参数化三次贝塞尔弦带与半圆环多边形实现，完整保留各列标志色、上下翻转的增强/减弱半圆方向、灰/彩双流向弦带及辐射状配对细胞标签。

Code: MIT. Synthetic data, generated preview PNG, thumbnail, and documentation: CC BY 4.0. External reference material is outside these licenses.
