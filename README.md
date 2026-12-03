# 单细胞与空间转录组分析代码

本仓库收录论文 *<论文标题>* 中人类肿瘤单细胞（scRNA-seq）与空间转录组（Visium HD）
的分析代码。代码为整理后的代表性版本，按模块编号组织，可用于复现论文主要图件。

## 1. 分析内容

空间转录组（RPCA 整合）
- 空间对象聚类与空间域识别
- RCTD 反卷积（major celltype 与 subtype 两套参考）
- KEGG 通路模块打分与空间可视化
- 重点基因空间表达与共定位
- SCENIC 转录因子活性（上皮 CNAs 与髓系两套）

单细胞（Harmony 整合）
- 8 对样本合并、聚类与细胞类型注释
- 肿瘤与髓系亚群细分
- 配对样本差异表达与多面板火山图
- CellChat 细胞通讯

伪批量（pseudobulk）配对差异分析
- 按患者聚合单细胞计数，得到患者级表达矩阵
- `~ patient + condition` 配对设计，统计单位为患者而非细胞
- 全基因 DESeq2 结果表、FDR 筛选、配对柱状图

## 2. 目录结构

```
.
├── analysis.R                        综合分析入口
├── README.md
├── LICENSE
├── .gitignore
├── config/
│   └── config.R                      唯一的路径与参数入口
├── functions/
│   └── utils.R                       通用函数
├── scripts/
│   ├── 00_setup.R                    依赖检查与目录准备
│   ├── 01_spatial_merge_cluster.R    空间聚类与空间域
│   ├── 02_rctd_deconvolution.R       RCTD 反卷积
│   ├── 03_rctd_spatial_plot.R        RCTD 权重空间图
│   ├── 04_pathway_score.R            通路模块打分
│   ├── 05_genelist_spatial.R         基因空间表达与共定位
│   ├── 06_scenic_tf_activity.R       SCENIC 转录因子
│   ├── 07_sc_merge_annotate.R        单细胞聚类与注释
│   ├── 08_sc_subcluster.R            亚群细分
│   ├── 09_sc_diff_volcano.R          配对差异与火山图
│   ├── 10_cellchat_interaction.R     细胞通讯
│   └── pseudobulk_diff/
│       ├── 00_naming.R               样本命名解析与设计矩阵校验
│       ├── 01_pseudobulk_deseq2.R    配对 DESeq2 差异分析
│       └── 02_plot_gene_pairs.R      指定基因的配对柱状图
├── metadata/
│   └── sample_sheet.csv              样本与分组对照表
├── data/
│   ├── README.md                     数据获取与放置说明
│   ├── sc-gene_expression.xls        单细胞患者级伪批量计数（16 样本）
│   └── sp-gene_expression.xls        空间转录组样本级伪批量计数（6 样本）
├── results/                          运行产物（不入库）
└── figures/                          成图（不入库）
```

## 3. 环境

R 主流程与伪批量分析：
- R >= 4.1.2
- Seurat >= 4.3 / SeuratObject >= 4.1
- DESeq2 >= 1.34.0（伪批量差异分析）
- argparser（命令行参数）

空间分析：
- spacexr >= 2.2.0（RCTD），STdeconvolve >= 1.3.1
- SCENIC >= 1.3.1，SCopeLoomR，AUCell >= 1.20
- CellChat >= 1.6.1，NMF，ggalluvial
- scRNAtoolVis，pheatmap，cowplot，patchwork
- viridis，RColorBrewer，paletteer，reshape2

版本明细见运行后生成的 `sessionInfo.txt`。

## 4. 快速开始

```bash
git clone https://github.com/Biglinboy/scRNA-spatial_analysis.git
cd scRNA-spatial_analysis

# 默认取当前目录为项目根，数据目录为上一级
export BJXW_PROJECT_ROOT=$(pwd)
export BJXW_DATA_ROOT=/path/to/data

Rscript analysis.R            # 主流程
Rscript analysis.R 04 05      # 只跑通路打分与基因空间图
```

伪批量差异分析单独运行（不需要 Seurat 对象）：

```bash
export BJXW_R_LIB=/path/to/R/library   # 若 DESeq2 不在默认库

# 1. 配对差异分析
Rscript scripts/pseudobulk_diff/01_pseudobulk_deseq2.R \
  --counts data/sc-gene_expression.xls \
  --prefix new16_ \
  --outdir results/pseudobulk

# 2. 指定基因的配对柱状图
Rscript scripts/pseudobulk_diff/02_plot_gene_pairs.R \
  --table results/pseudobulk/new16_all_genes.tsv \
  --prefix new16_ \
  --genes JUN,CCL3,CCL4,EGFR \
  --outdir results/pseudobulk
```

## 5. 伪批量分析说明

**统计单位是患者，不是细胞。** 单细胞直接按细胞做检验会因伪重复（pseudoreplication）
高估显著性；本流程先按患者聚合为伪批量，再用 `~ patient + condition` 配对设计，
把同一患者两组之间的配对效应扣除。

**配对结构自动识别。** `00_naming.R` 支持两种样本命名：

| 命名规则 | 示例 | 对比 | 配对数 |
|---|---|---|---|
| `^[CP][0-9]+$` | C1 / P1 … C11 / P11 | C vs P | 8 |
| `^GBM[0-9]+_[CP]_(Tumor\|Normal)$` | GBM6_C_Tumor | Tumor vs Normal | 3 |

脚本会校验「每个患者在每个条件下恰好 1 个样本」，并检查设计矩阵满秩；
不满足时直接报错并打印实际分布表。

**与论文一致的关键设置：**
- 不做基因预过滤，保留全部基因（30068 个）
- `independentFiltering = FALSE`
- `cooksCutoff = FALSE`
- FDR 校正用 BH

**输出文件：**

| 文件 | 内容 |
|---|---|
| `<prefix>all_genes.tsv` | 全部基因的 baseMean、log2FC、lfcSE、stat、pvalue、padj，以及每个样本的原始与标准化计数 |
| `<prefix>FDR005.tsv` | padj < 0.05 |
| `<prefix>FDR005_abslogFC1.tsv` | padj < 0.05 且 \|log2FC\| >= 1 |
| `<prefix>samples.tsv` | 文库大小与大小因子 |
| `<prefix>design.tsv` | 设计矩阵 |
| `<prefix>sessionInfo.txt` | 环境记录 |
| `<prefix>README.txt` | 本次运行摘要 |
| `<prefix>.pdf/.png` | 配对柱状图（log10(标准化表达+1)） |
| `<prefix>statistics.tsv` | 图中基因的 p 值与 padj，直接取自 DESeq2 表 |

出图脚本不做任何新检验：p 值与 padj 原样复制自 DESeq2 结果表；
柱高为 log10(标准化表达+1) 的均值，误差棒为该尺度下的 SD，散点为单个患者。

**已知结果（8 对 C/P，C1-P1 … C11-P11）：**

30068 个基因中，FDR < 0.05 共 302 个；其中 log2FC >= 1 上调 31 个、<= -1 下调 55 个。

| 基因 | log2FC | pvalue | padj |
|---|---|---|---|
| JUN | -0.94 | 2.42e-06 | 0.0012 |
| CCL3 | -1.71 | 0.0341 | 0.342 |
| CCL4 | -1.74 | 0.0308 | 0.328 |
| EGFR | -0.13 | 0.717 | 1.000 |

**CCL3 与 CCL4 在患者水平未通过多重检验校正**（padj 分别为 0.342 与 0.328），
正文表述应与此一致：可作为趋势呈现，不应写成显著性差异。
细胞水平的差异表达、富集与通讯结果应标注为探索性（exploratory）。

## 6. 代码与图对应

| 图 | 脚本 |
|---|---|
| 空间 UMAP、空间域 | 01 |
| RCTD major / subtype 比例图 | 02, 03 |
| 通路得分空间图 | 04 |
| 重点基因空间表达、共定位 | 05 |
| TF rank 图与活性热图 | 06 |
| 单细胞 UMAP、注释、点图 | 07 |
| 肿瘤 / 髓系亚群 | 08 |
| 配对差异多火山图 | 09 |
| 细胞通讯网络与信号流 | 10 |
| 患者水平配对差异、JUN/CCL3/CCL4/EGFR 柱状图 | pseudobulk_diff 01, 02 |

## 7. 数据可用性

- 原始测序数据：GSA-Human（HRA 编号见论文 Data Availability）
- 患者级伪批量计数矩阵：`data/sc-gene_expression.xls`（本仓库，16 样本 × 30068 基因）
- 单细胞与空间对象（.rds / .h5ad）：体积超出 GitHub 单文件限制，存放于 Zenodo / Figshare，
  DOI 见论文 Data Availability；`data/README.md` 说明所需对象的结构与字段

## 8. 说明

- 主流程脚本不含绝对路径，换机器只需改 `config/config.R` 或设环境变量
- 伪批量脚本通过命令行参数传路径，不依赖配置文件
- 随机种子固定为 42，关键参数集中在配置文件
- 聚类编号到细胞类型的映射需按各自数据核对

## 9. 许可与联系

代码采用 MIT 许可证，见 `LICENSE`。
通讯作者：<name>, <email>
代码维护：<name>, <email>
