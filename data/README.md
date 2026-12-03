# 数据说明

本仓库只包含可直接公开的派生数据；原始测序与单细胞对象因体积或受控访问限制不入库。

## 1. 仓库内数据

### data/sc-gene_expression.xls（单细胞）

单细胞按患者聚合的伪批量计数矩阵，`pseudobulk_diff` 流程的输入。

- 维度：30068 个基因（行）× 16 个样本（列）
- 行名：基因 symbol；列名：样本 ID
- 取值：整数计数（已按患者聚合，未做标准化）
- 样本：C1 C2 C3 C6 C7 C8 C9 C11 | P1 P2 P3 P6 P7 P8 P9 P11
- 配对：C1-P1、C2-P2、C3-P3、C6-P6、C7-P7、C8-P8、C9-P9、C11-P11（共 8 对）

该矩阵已去除样本可识别信息，仅保留编号。如需用于其他队列，请按相同格式准备。

### data/sp-gene_expression.xls（空间转录组）

空间转录组按样本聚合的伪批量计数矩阵，与单细胞矩阵同一格式，
由 `merge_spatial_cluster.rds` 的 `Spatial` assay 原始计数按 `orig.ident` 求和得到。

- 维度：32508 个基因（行）× 6 个样本（列）
- 行名：基因 symbol；列名：样本 ID
- 取值：整数计数（spot 级计数按样本求和，未做标准化）
- 样本与 spot 数：

| 样本 | spot 数 | 总计数 |
|---|---|---|
| GBM6_C_Tumor | 18,052 | 见下表 |
| GBM6_P_Normal | 20,328 | |
| GBM7_C_Tumor | 56,221 | |
| GBM7_P_Normal | 50,264 | |
| GBM8_C_Tumor | 52,168 | |
| GBM8_P_Normal | 53,623 | |

- 配对：GBM6、GBM7、GBM8 三对；`_C_` 为肿瘤侧，`_P_` 为对照侧（`_P_Normal`）
- 样本命名符合 `^GBM[0-9]+_[CP]_(Tumor|Normal)$`，可直接用 `pseudobulk_diff` 流程分析（3 对配对，对比 Tumor vs Normal）

注意：空间样本只有 3 对配对，统计功效有限，结果宜作为与单细胞结论的一致性验证，
而非独立确证。

