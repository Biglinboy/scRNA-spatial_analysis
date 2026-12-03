#!/usr/bin/env Rscript
# =============================================================
# 01_pseudobulk_deseq2.R
# 单细胞按患者聚合后的 pseudobulk 配对差异表达（DESeq2）
#
# 设计：~ patient + condition
#   patient 作为区组因子，把同一患者的两组配对效应扣除。
#   这是回应"细胞水平检验存在伪重复"的关键：统计单位是患者，不是细胞。
#
# 与论文一致的设置：
#   不做基因预过滤，保留全部基因
#   independentFiltering = FALSE
#   cooksCutoff = FALSE
#   FDR 校正用 BH
#
# 用法：
#   Rscript 01_pseudobulk_deseq2.R \
#     --counts ../../data/gene_expression.xls \
#     --prefix new16_ \
#     --outdir results/pseudobulk
#
# DESeq2 不在默认库时，用 --lib 指定库路径，或设环境变量 BJXW_R_LIB。
# =============================================================

suppressPackageStartupMessages(library(argparser))

argv <- arg_parser("Pseudobulk paired differential expression (DESeq2)")
argv <- add_argument(argv, "--counts", help = "pseudobulk 计数矩阵（基因 x 样本，整数）")
argv <- add_argument(argv, "--prefix", default = "", help = "输出文件前缀")
argv <- add_argument(argv, "--outdir", default = "results/pseudobulk", help = "输出目录")
argv <- add_argument(argv, "--lib", default = Sys.getenv("BJXW_R_LIB", ""),
                     help = "额外的 R 库路径（DESeq2 所在处），可用 BJXW_R_LIB 环境变量")
argv <- parse_args(argv)

script_dir <- tryCatch(
  dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
  error = function(e) "."
)
if (!file.exists(file.path(script_dir, "00_naming.R"))) script_dir <- "scripts/pseudobulk_diff"
source(file.path(script_dir, "00_naming.R"))

if (nzchar(argv$lib)) .libPaths(c(argv$lib, .libPaths()))
suppressPackageStartupMessages(library(DESeq2))

if (!dir.exists(argv$outdir)) dir.create(argv$outdir, recursive = TRUE)
out <- function(suffix) file.path(argv$outdir, paste0(argv$prefix, suffix))

## ---------------- 1. 读入计数矩阵 ----------------
x <- as.matrix(read.delim(argv$counts, row.names = 1, check.names = FALSE))
storage.mode(x) <- "double"

stopifnot(
  all(is.finite(x)),
  all(x >= 0),
  all(x == round(x)),                       # 必须是整数计数
  max(x) < .Machine$integer.max,
  !anyDuplicated(rownames(x))
)

samples <- colnames(x)
cat("计数矩阵：", nrow(x), " 基因 x ", ncol(x), " 样本\n", sep = "")
cat("样本：", paste(samples, collapse = ", "), "\n\n", sep = "")

## ---------------- 2. 识别配对结构 ----------------
parsed <- parse_samples(samples)
m <- build_design(samples, parsed)
ids <- levels(m$patient)
cat("配对设计：", length(ids), " 对（", paste(ids, collapse = ", "), "）\n", sep = "")
cat("对比：", parsed$note, "\n\n", sep = "")

## ---------------- 3. DESeq2 ----------------
storage.mode(x) <- "integer"
dds <- DESeqDataSetFromMatrix(x, m, design = ~ patient + condition)
dds <- DESeq(dds, test = "Wald", fitType = "parametric",
             minReplicatesForReplace = Inf, parallel = FALSE)

res <- results(dds, contrast = parsed$contrast, alpha = 0.05,
               independentFiltering = FALSE, cooksCutoff = FALSE)

tab <- data.frame(gene = rownames(res), as.data.frame(res), row.names = NULL)
norm <- counts(dds, normalized = TRUE)
for (s in samples) {
  tab[[paste0(s, "_counts")]]     <- x[tab$gene, s]
  tab[[paste0(s, "_normalized")]] <- norm[tab$gene, s]
}

tab$status <- ifelse(
  is.na(tab$padj), "Not_testable",
  ifelse(tab$padj < 0.05 & tab$log2FoldChange >=  1, "Up",
  ifelse(tab$padj < 0.05 & tab$log2FoldChange <= -1, "Down", "Not_significant"))
)
tab <- tab[order(tab$padj, tab$pvalue, na.last = TRUE), ]

write_tab <- function(d, suffix) {
  write.table(d, out(suffix), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
write_tab(tab, "all_genes.tsv")
write_tab(tab[!is.na(tab$padj) & tab$padj < 0.05, ], "FDR005.tsv")
write_tab(tab[tab$status %in% c("Up", "Down"), ], "FDR005_abslogFC1.tsv")
write_tab(data.frame(gene = rownames(x), retained = TRUE), "gene_filter.tsv")
write_tab(cbind(m, library_size = colSums(x), size_factor = sizeFactors(dds)), "samples.tsv")
write_tab(data.frame(sample = samples,
                     model.matrix(~ patient + condition, m),
                     check.names = FALSE), "design.tsv")

## ---------------- 4. 回读校验 ----------------
back <- read.delim(out("all_genes.tsv"), check.names = FALSE)
stopifnot(identical(back$gene, tab$gene), nrow(back) == nrow(x))

for (k in c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")) {
  stopifnot(isTRUE(all.equal(back[[k]], as.data.frame(res)[back$gene, k],
                             tolerance = 1e-10)))
}
for (s in samples) {
  stopifnot(all(back[[paste0(s, "_counts")]] == x[back$gene, s]))
  stopifnot(isTRUE(all.equal(back[[paste0(s, "_normalized")]],
                             as.numeric(norm[back$gene, s]), tolerance = 1e-10)))
}
idx <- which(!is.na(res$padj))
stopifnot(isTRUE(all.equal(as.numeric(res$padj[idx]),
                           p.adjust(res$pvalue[idx], "BH"), tolerance = 1e-10)))

saveRDS(dds, out("model.rds"))
writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))

## ---------------- 5. 汇总 ----------------
summary_lines <- c(
  paste("Input genes:", nrow(x)),
  paste("Retained genes:", nrow(x)),
  paste("Non-NA p-values:", sum(!is.na(tab$pvalue))),
  paste("Non-NA adjusted p-values:", sum(!is.na(tab$padj))),
  paste("FDR < 0.05:", sum(tab$padj < 0.05, na.rm = TRUE)),
  paste("Up with log2FC >= 1:", sum(tab$status == "Up")),
  paste("Down with log2FC <= -1:", sum(tab$status == "Down")),
  "",
  "No count prefilter; all source genes retained.",
  "Independent filtering disabled; Cook cutoff disabled.",
  paste("Input:", basename(argv$counts)),
  paste0("Design: ~ patient + condition, ", length(ids), " pairs; ", parsed$note, "."),
  "Only all-zero genes can have NA model statistics.",
  "Statistical unit is the patient, not the cell; interpret with the small number of pairs in mind."
)
writeLines(summary_lines, out("README.txt"))

cat(paste(summary_lines, collapse = "\n"), "\n\n")
cat("VERIFIED paired design, all genes retained, readback, counts, normalized counts and BH correction\n")
