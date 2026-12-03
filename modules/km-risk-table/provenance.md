# Provenance and scope

Visual inspiration: https://rpkgs.datanovia.com/survminer/reference/ggsurvplot.html
Reference label: survminer 官方 ggsurvplot 示例 · KM 生存曲线与风险表

Third-party source images, article text, PDFs, and original tutorial implementations are not distributed or relicensed. The submitted R scripts are clean-room plotting-layer implementations with portable relative input paths and explicit/temporary output handling.

Inputs are independently generated synthetic examples for demonstrating the plotting layer. Upstream analytical workflows were not executed and scientific conclusions were not assessed. Local Library selectors, approval receipts, raw logs, and machine-local paths are excluded.

Visual comparison notes: 参考 survminer 官方 ggsurvplot 经典版式（顶部图例、双色曲线与半透明阶梯置信带、删失十字刻度、中位生存水平/垂直参考虚线、左下角 Log-rank P 值与底部对齐的 Number at risk 风险表）；使用 patchwork 组合主图与风险表并严格校验横轴范围与各时间点在险人数一致。

Code: MIT. Synthetic data, generated preview PNG, thumbnail, and documentation: CC BY 4.0. External reference material is outside these licenses.
