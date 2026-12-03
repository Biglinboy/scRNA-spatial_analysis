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

## 2. 需另行下载的数据

### 原始测序数据

存放于 GSA-Human（受控访问），HRA 编号与审稿人访问方式见论文 Data Availability。

### 单细胞与空间对象（.rds / .h5ad）

以下对象体积超出 GitHub 单文件 100 MB 限制，存放于 Zenodo / Figshare，
DOI 见论文 Data Availability。下载后按下列结构放置，
并在 `config/config.R` 或环境变量 `BJXW_DATA_ROOT` 中指向该目录：

```
<data_root>/
├── Seurat/
│   ├── new16Harmony/
│   │   ├── merge_rds/merge_data.rds          单细胞合并对象（约 1.6 GB）
│   │   └── 8.subcluster/
│   │       ├── Tumor/Tumor_subcluster.rds    肿瘤亚群对象（约 800 MB）
│   │       └── Myeloid/Myeloid_subcluster.rds 髓系亚群对象（约 545 MB）
│   └── RPCA/
│       ├── merge_spatial_cluster.rds         空间合并对象
│       ├── 5.RCTD/CNAs_result.rds            上皮亚群对象
│       ├── 5.RCTD/Myeloid_result.rds         髓系亚群对象
│       └── 14.Scenic/CNAs/result/CNAs_Finished.loom
└── script/
    └── getGoTerm/Human_kegg_gene_sets_symbols.xls
```

## 3. 关键对象的结构要求

复现主流程时，输入对象需具备以下字段：

| 对象 | 必需内容 |
|---|---|
| 单细胞合并对象 | `harmony` 降维；`seurat_clusters`、`annot`、`group`、`orig.ident` 四列 |
| 空间合并对象 | `orig.ident`、`seurat_clusters`；`@images` 内需有坐标，供 RCTD 取 `imagerow` / `imagecol` |
| 亚群对象 | `subtype` / `subtype2`（亚群标签）与 `group` 列 |
| SCENIC loom | `Regulons` 与 `RegulonsAUC` 两个属性 |

`pseudobulk_diff` 流程不依赖上述对象，只需要 `data/sc-gene_expression.xls`（单细胞）或 `data/sp-gene_expression.xls`（空间）
或同格式的计数矩阵。

## 4. 从单细胞对象重建伪批量矩阵

若需从原始对象重新聚合（而非使用已提供的 `gene_expression.xls`），
可按以下逻辑：对每个患者、每个细胞类型，把该组内所有细胞的原始计数按基因求和，
得到 16 列（8 对 × 2 组）的整数矩阵。注意三点：

1. 必须用**原始计数**（`counts` slot），不能用标准化后的表达
2. 聚合前确认细胞类型命名在各样本间一致
3. 聚合后记录每个患者每组的细胞数，细胞数过少（如 < 10）的组合应在方法学中说明

本仓库提供的 `gene_expression.xls` 即按此逻辑生成，可直接作为参考对照。

## 5. 复现性说明

`pseudobulk_diff` 流程已实测可复现：用 `data/sc-gene_expression.xls` 重跑，
JUN / CCL3 / CCL4 / EGFR 的 log2FC 与 p 值与原结果逐位相同
（最大差值 0），全部 30068 个基因的结果表行数一致。
