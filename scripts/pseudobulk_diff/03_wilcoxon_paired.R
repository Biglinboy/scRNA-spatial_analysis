#!/usr/bin/env Rscript
# =============================================================
# 03_wilcoxon_paired.R
# 在 donor-level pseudobulk 标准化值上做配对 Wilcoxon 符号秩检验
#
# 与 01/02 的分工：
#   01_pseudobulk_deseq2.R  -> DESeq2 median-of-ratios 标准化 + 全基因组 Wald 检验
#   02_plot_gene_pairs.R    -> 用 DESeq2 的 p 值画图
#   03_wilcoxon_paired.R    -> 用 DESeq2 标准化值，对预设基因做配对 Wilcoxon（本脚本）
#
# 论文中重点基因图的 p 值来自本脚本，不是 DESeq2 Wald 检验。
#
# 用法：
#   Rscript 03_wilcoxon_paired.R \
#     --table results/pseudobulk/new16_all_genes.tsv \
#     --prefix new16_wilcoxon_ \
#     --genes JUN,CCL3,CCL4,MKI67,EGFR \
#     --outdir results/pseudobulk
#
# 输出：
#   <prefix>wilcoxon_stats.tsv   每个基因的 n、统计量、p、显著性标记
#   <prefix>wilcoxon_expression.tsv  作图用的长表（含每个 donor 的配对值）
#   <prefix>wilcoxon.pdf / .png  配对柱状图
#   <prefix>wilcoxon_README.txt  本次运行的说明
# =============================================================

suppressPackageStartupMessages(library(argparser))

argv <- arg_parser("Paired Wilcoxon signed-rank test on donor-level pseudobulk values")
argv <- add_argument(argv, "--table", help = "all_genes.tsv from 01_pseudobulk_deseq2.R")
argv <- add_argument(argv, "--prefix", default = "", help = "输出文件名前缀")
argv <- add_argument(argv, "--outdir", default = "results/pseudobulk", help = "输出目录")
argv <- add_argument(argv, "--genes", default = "JUN,CCL3,CCL4,MKI67,EGFR",
                     help = "逗号分隔的基因列表")
argv <- add_argument(argv, "--group1", default = "match",
                     help = "C 组显示名（图例与坐标轴）")
argv <- add_argument(argv, "--group2", default = "mismatch",
                     help = "P 组显示名（图例与坐标轴）")
argv <- add_argument(argv, "--exact", default = "TRUE",
                     help = "是否使用精确检验，TRUE/FALSE")
argv <- parse_args(argv)

if (!dir.exists(argv$outdir)) dir.create(argv$outdir, recursive = TRUE)
out <- function(suffix) file.path(argv$outdir, paste0(argv$prefix, suffix))

genes   <- trimws(strsplit(argv$genes, ",")[[1]])
use_exact <- toupper(argv$exact) == "TRUE"
label_C <- argv$group1
label_P <- argv$group2

## ---------------- 1. 读入 ----------------
x <- read.delim(argv$table, check.names = FALSE)
if (!all(c("gene", "pvalue", "padj") %in% names(x))) {
  stop("输入表缺少 gene / pvalue / padj 列，请使用 01_pseudobulk_deseq2.R 产出的 all_genes.tsv")
}

cc <- grep("^C[0-9]+_normalized$", colnames(x), value = TRUE)
pc <- grep("^P[0-9]+_normalized$", colnames(x), value = TRUE)
if (length(cc) == 0 || length(pc) == 0) {
  stop("输入表中没有 C*_normalized / P*_normalized 列")
}
if (length(cc) != length(pc)) {
  stop(sprintf("C 组 %d 列与 P 组 %d 列数量不等，无法配对", length(cc), length(pc)))
}

# 按编号配对，确保 C1 对 P1，而不是按列顺序硬对
id_c <- sub("^C([0-9]+)_normalized$", "\\1", cc)
id_p <- sub("^P([0-9]+)_normalized$", "\\1", pc)
if (!setequal(id_c, id_p)) {
  stop("C 组与 P 组的 donor 编号不一致：C=", paste(id_c, collapse = ","),
       " P=", paste(id_p, collapse = ","))
}
pc <- pc[match(id_c, id_p)]
donors <- id_c

cat("配对数：", length(donors), "（", paste0("C", donors, "-P", donors, collapse = ", "), "）\n", sep = "")

## ---------------- 2. 逐基因检验 ----------------
mark <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  "ns"
}

stats_list <- list()
long_list  <- list()

for (g in genes) {
  if (!g %in% x$gene) {
    warning("基因不在表中，跳过: ", g)
    next
  }
  row <- x[x$gene == g, , drop = FALSE][1, ]
  C <- as.numeric(row[cc])
  P <- as.numeric(row[pc])

  if (any(!is.finite(C)) || any(!is.finite(P))) {
    warning("基因含非有限值，跳过: ", g)
    next
  }

  wt <- tryCatch(
    suppressWarnings(wilcox.test(C, P, paired = TRUE, alternative = "two.sided",
                                 exact = use_exact)),
    error = function(e) NULL
  )
  method <- if (use_exact) "exact" else "normal approximation"
  if (is.null(wt)) {
    wt <- suppressWarnings(wilcox.test(C, P, paired = TRUE,
                                       alternative = "two.sided", exact = FALSE))
    method <- "normal approximation (exact failed)"
  }

  diffs <- C - P
  stats_list[[g]] <- data.frame(
    gene        = g,
    n_pairs     = length(donors),
    n_C_gt_P    = sum(diffs > 0),
    n_C_lt_P    = sum(diffs < 0),
    n_ties      = sum(diffs == 0),
    median_diff = round(median(diffs), 4),
    V_statistic = as.numeric(wt$statistic),
    p_value     = signif(wt$p.value, 6),
    method      = method,
    signif      = mark(wt$p.value),
    deseq2_pvalue = signif(row$pvalue, 6),
    deseq2_padj   = signif(row$padj, 6),
    stringsAsFactors = FALSE
  )

  long_list[[g]] <- rbind(
    data.frame(gene = g, donor = donors, group = label_C,
               normalized_expression = C, stringsAsFactors = FALSE),
    data.frame(gene = g, donor = donors, group = label_P,
               normalized_expression = P, stringsAsFactors = FALSE)
  )

  cat(sprintf("  %-7s n=%d  V=%.0f  p=%.4g  %s  (DESeq2 p=%.3g, padj=%.3g)\n",
              g, length(donors), as.numeric(wt$statistic), wt$p.value,
              mark(wt$p.value), row$pvalue, row$padj))
}

if (length(stats_list) == 0) stop("没有基因完成检验")

stats <- do.call(rbind, stats_list)
rownames(stats) <- NULL
long  <- do.call(rbind, long_list)
rownames(long) <- NULL

write.table(stats, out("wilcoxon_stats.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(long,  out("wilcoxon_expression.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

## ---------------- 3. 出图 ----------------
# 柱高为组内均值，误差棒为标准差，散点为单个 donor，同一 donor 的两组用线连接
n_genes <- length(unique(stats$gene))
n_col   <- min(3, n_genes)
n_row   <- ceiling(n_genes / n_col)

draw <- function() {
  par(mfrow = c(n_row, n_col),
      mar = c(4.2, 4.8, 4.2, 1.0),
      oma = c(1.2, 0, 1.2, 0))

  for (g in stats$gene) {
    d <- long[long$gene == g, ]
    lv <- c(label_C, label_P)
    v1 <- d$normalized_expression[d$group == label_C]
    v2 <- d$normalized_expression[d$group == label_P]

    mu  <- c(mean(v1), mean(v2))
    sdv <- c(sd(v1), sd(v2))
    top <- max(c(v1, v2, mu + sdv)) * 1.32

    xx <- barplot(mu, names.arg = lv, col = c("#BEBEBE", "#5B9BD5"),
                  border = NA, ylim = c(0, top),
                  ylab = "Normalized expression (Counts)",
                  main = g, las = 1, cex.names = 0.85)
    arrows(xx, pmax(0, mu - sdv), xx, mu + sdv,
           angle = 90, code = 3, length = 0.05)

    # donor 配对连线
    for (j in seq_along(donors)) {
      a <- v1[match(donors[j], d$donor[d$group == label_C])]
      b <- v2[match(donors[j], d$donor[d$group == label_P])]
      if (is.na(a) || is.na(b)) next
      lines(xx, c(a, b), col = adjustcolor("grey45", alpha.f = 0.55),
            lty = (j - 1) %% 6 + 1)
      points(xx, c(a, b), pch = 16, cex = 0.8,
             col = adjustcolor("#2C3E50", alpha.f = 0.75))
    }

    st <- stats[stats$gene == g, ]
    lab <- if (st$p_value < 0.01) {
      paste0("** (P < 0.01)")
    } else if (st$p_value < 0.05) {
      paste0("* (P < 0.05)")
    } else {
      paste0("ns (P = ", formatC(st$p_value, format = "f", digits = 4), ")")
    }
    text(mean(xx), top * 0.95, lab, cex = 0.95, font = 2)
  }
}

pdf(out("wilcoxon.pdf"), width = 10.5, height = 3.9 * n_row, useDingbats = FALSE)
draw(); dev.off()
png(out("wilcoxon.png"), width = 3150, height = 1170 * n_row, res = 300, type = "cairo")
draw(); dev.off()

## ---------------- 4. 说明与记录 ----------------
writeLines(c(
  paste("Input:", basename(argv$table)),
  paste("Genes:", paste(stats$gene, collapse = ", ")),
  paste("Pairs:", length(donors), "（", paste0("C", donors, "-P", donors, collapse = ", "), "）"),
  paste("Test: two-sided Wilcoxon signed-rank, paired by donor, exact =", use_exact),
  paste("Input values: DESeq2 median-of-ratios normalized counts, columns C*_normalized / P*_normalized"),
  paste0("Group labels: ", label_C, " = C group, ", label_P, " = P group"),
  "No multiple-testing correction; the gene set was pre-specified.",
  "P values here differ from the DESeq2 Wald test in 01: DESeq2 is used for normalization only.",
  "Note: exact p values for n=8 are discrete; ties or zero differences may make the test fall back to a normal approximation."
), out("wilcoxon_README.txt"))

writeLines(capture.output(sessionInfo()), out("wilcoxon_sessionInfo.txt"))

cat("\n完成，输出目录：", argv$outdir, "\n")
print(stats[, c("gene", "n_pairs", "V_statistic", "p_value", "signif",
                "deseq2_pvalue", "deseq2_padj")], row.names = FALSE)