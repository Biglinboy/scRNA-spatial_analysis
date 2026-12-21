# 数据说明

本仓库只包含可直接公开的派生数据；原始测序与单细胞对象因体积或受控访问限制不入库。

## 1. 仓库内数据

### data/Donor-level pseudobulk_differential_expression.xls（单细胞）

单细胞 donor 级配对差异表达的结果表，`02_plot_gene_pairs.R` 与
`03_wilcoxon_paired.R` 的输入。

- 维度：30068 个基因（行）× 40 列
- 列结构：`gene`、`baseMean`、`log2FoldChange`、`lfcSE`、`stat`、`pvalue`、`padj`，
  随后是每个样本的 `<sample>_counts` 与 `<sample>_normalized`，最后是 `status`
- 样本：C1 C2 C3 C11 C7 C8 C9 C6 | P1 P2 P3 P11 P7 P8 P9 P6
- 配对：C1-P1、C2-P2、C3-P3、C6-P6、C7-P7、C8-P8、C9-P9、C11-P11（共 8 对）
- 生成方式：原始 UMI 计数按患者求和 → DESeq2 median-of-ratios 标准化 →
  `~ patient + condition` 配对设计做 Wald 检验（全基因组筛选）
- 重点基因的 p 值另有来源：`03_wilcoxon_paired.R` 用 `*_normalized` 列做配对
  Wilcoxon 符号秩检验，详见主 README 第 5 节

注意：本文件是**结果表**，不是计数矩阵，不能作为 `01_pseudobulk_deseq2.R`
的 `--counts` 输入；所需的伪批量计数矩阵见本节末的网盘链接。

该表已去除样本可识别信息，仅保留编号。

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

## 2. 其他数据

单细胞与空间转录组的其他相关数据（含伪批量计数矩阵、Seurat 对象等）存放在：

https://pan.baidu.com/s/1JY6AgxQUNb9acM2xZCFFJw?pwd=6857 提取码: 6857

