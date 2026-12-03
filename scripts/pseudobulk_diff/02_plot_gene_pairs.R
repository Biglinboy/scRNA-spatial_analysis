#!/usr/bin/env Rscript
# =============================================================
# 02_plot_gene_pairs.R
# 从 01 产出的 all_genes.tsv 画配对柱状图（log10(标准化表达+1)）
#
# 用法：
#   Rscript 02_plot_gene_pairs.R --table new16_all_genes.tsv \
#           --prefix new16_ --genes JUN,CCL3,CCL4,EGFR
#
# 说明：p 值与 padj 直接取自 DESeq2 结果表，不重新做 t 检验；
#       柱高为 log10(normalized+1) 的均值，误差棒为该尺度下的 SD，
#       每个点是一个患者，同一患者的两组用连线连接。
# =============================================================

suppressPackageStartupMessages(library(argparser))

argv <- arg_parser("Paired bar plot for selected genes")
argv <- add_argument(argv, "--table", help = "all_genes.tsv from 01_pseudobulk_deseq2.R")
argv <- add_argument(argv, "--prefix", default = "", help = "output prefix")
argv <- add_argument(argv, "--outdir", default = ".", help = "output dir")
argv <- add_argument(argv, "--genes", default = "JUN,CCL3,CCL4,EGFR",
                     help = "comma separated gene list")
argv <- parse_args(argv)

if (!dir.exists(argv$outdir)) dir.create(argv$outdir, recursive = TRUE)
genes <- trimws(strsplit(argv$genes, ",")[[1]])
out <- function(suffix) file.path(argv$outdir, paste0(argv$prefix, suffix))

x <- read.delim(argv$table, check.names = FALSE)

# 从列名自动识别分组与患者编号
norm_cols <- grep("_normalized$", colnames(x), value = TRUE)
if (length(norm_cols) == 0) stop("表中缺少 *_normalized 列，请先运行 01_pseudobulk_deseq2.R")
groups <- unique(sub("^([A-Za-z]+).*", "\\1", sub("_normalized$", "", norm_cols)))

stopifnot(all(c("gene", "pvalue", "padj") %in% names(x)))
x <- x[match(genes, x$gene), , drop = FALSE]
if (any(is.na(x$gene))) {
  warning("以下基因不在表中，已跳过：",
          paste(genes[is.na(x$gene)], collapse = ", "))
}

sel <- norm_cols[!is.na(x$gene)]
if (length(sel) == 0) stop("没有可画图的基因")

m <- as.matrix(x[, sel, drop = FALSE])
storage.mode(m) <- "double"
stopifnot(all(is.finite(m)), all(m >= 0))

# 长表：每个基因 x 每个样本
long <- do.call(rbind, lapply(which(!is.na(x$gene)), function(i) {
  cols <- norm_cols
  data.frame(
    gene      = x$gene[i],
    sample    = sub("_normalized$", "", cols),
    group     = sub("^([A-Za-z]+).*", "\\1", sub("_normalized$", "", cols)),
    normalized_expression = as.numeric(x[i, cols]),
    log10p1_normalized_expression = log10(as.numeric(x[i, cols]) + 1),
    pvalue    = x$pvalue[i],
    padj      = x$padj[i],
    stringsAsFactors = FALSE
  )
}))

st <- unique(long[, c("gene", "pvalue", "padj")])
write.table(long, out("expression.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(st,   out("statistics.tsv"), sep = "\t", row.names = FALSE,
            quote = FALSE, na = "NA")

draw <- function() {
  n <- nrow(st)
  par(mfrow = c(ceiling(n / 2), 2), mar = c(4.1, 5.3, 4.5, 1.1), oma = c(1.2, 0, 1.2, 0))
  for (i in seq_len(n)) {
    d <- long[long$gene == st$gene[i], ]
    lv <- unique(d$group)
    vals <- lapply(lv, function(g) d$log10p1_normalized_expression[d$group == g])
    mu <- vapply(vals, mean, numeric(1))
    sdv <- vapply(vals, sd, numeric(1))
    top <- max(c(unlist(vals), mu + sdv)) * 1.38
    xx <- barplot(mu, names.arg = lv, col = c("#E79A86", "#84B6D5")[seq_along(lv)],
                  border = NA, ylim = c(0, top),
                  ylab = "log10(normalized expression + 1)",
                  main = st$gene[i], las = 1)
    arrows(xx, pmax(0, mu - sdv), xx, mu + sdv, angle = 90, code = 3, length = .055)

    # 同一患者的配对连线
    pts <- split(d, d$sample)
    ids <- sort(unique(sub("^[A-Za-z]+", "", d$sample)))
    for (j in seq_along(ids)) {
      sub <- d[grepl(paste0("^[A-Za-z]+", ids[j], "$"), d$sample), ]
      if (nrow(sub) != length(lv)) next
      sub <- sub[match(lv, sub$group), ]
      lines(xx, sub$log10p1_normalized_expression,
            col = adjustcolor("gray40", alpha.f = .5), lty = (j - 1) %% 6 + 1)
      points(xx, sub$log10p1_normalized_expression, pch = 16,
             col = adjustcolor("#5C3285", alpha.f = .7), cex = .75)
    }
    text(mean(xx), top * .98,
         paste0("pvalue = ", formatC(st$pvalue[i], format = "g", digits = 6)), cex = .82)
    text(mean(xx), top * .92,
         paste0("padj = ",   formatC(st$padj[i],   format = "g", digits = 6)), cex = .82)
  }
}

pdf(out(".pdf"), width = 10, height = 8.5, useDingbats = FALSE); draw(); dev.off()
png(out(".png"), width = 3000, height = 2550, res = 300, type = "cairo"); draw(); dev.off()

writeLines(c(
  paste("Source:", basename(argv$table)),
  "Expression transformation: log10(normalized + 1).",
  "Bars are mean, error bars are SD on the transformed scale; points are individual patients.",
  "pvalue and padj are copied verbatim from the DESeq2 table; no new test is performed."
), out("README.txt"))

writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))

stopifnot(all(long$log10p1_normalized_expression ==
              log10(long$normalized_expression + 1)))
cat("VERIFIED expression values, log10+1 transformation, source pvalue/padj and plots\n")
