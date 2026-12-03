#' 解析 pseudobulk 样本名，返回配对结构
#'
#' 支持两种命名规则：
#'   C1/P1 ... C11/P11             8 对，对比 C vs P
#'   GBM6_C_Tumor / GBM6_P_Normal  3 对，对比 Tumor vs Normal
#'
#' @param samples 样本名向量（矩阵列名）
#' @return list(patient, group, group_levels, contrast, note)
parse_samples <- function(samples) {
  samples <- as.character(samples)

  if (all(grepl("^[CP][0-9]+$", samples))) {
    patient <- sub("^[CP]", "", samples)
    group   <- sub("^([CP])[0-9]+$", "\\1", samples)
    return(list(
      patient      = patient,
      group        = group,
      group_levels = c("P", "C"),
      contrast     = c("condition", "C", "P"),
      note         = "C versus P; positive log2FC means higher in C"
    ))
  }

  if (all(grepl("^GBM[0-9]+_[CP]_(Tumor|Normal)$", samples))) {
    patient <- sub("_[CP]_(Tumor|Normal)$", "", samples)
    group   <- sub("^.*_", "", samples)
    return(list(
      patient      = patient,
      group        = group,
      group_levels = c("Normal", "Tumor"),
      contrast     = c("condition", "Tumor", "Normal"),
      note         = "Tumor versus Normal; positive log2FC means higher in Tumor"
    ))
  }

  stop("无法识别样本命名规则。\n",
       "  支持 ^[CP][0-9]+$（如 C1/P1）\n",
       "  或   ^GBM[0-9]+_[CP]_(Tumor|Normal)$（如 GBM6_C_Tumor）\n",
       "  实际列名：", paste(head(samples, 6), collapse = ", "))
}

#' 按配对结构校验并构建设计表
#' @param samples 样本名
#' @param parsed parse_samples() 的返回值
#' @return data.frame，含 sample / patient / condition
build_design <- function(samples, parsed) {
  ids <- sort(unique(parsed$patient))
  m <- data.frame(
    row.names = samples,
    sample    = samples,
    patient   = factor(parsed$patient, levels = ids),
    condition = factor(parsed$group, levels = parsed$group_levels)
  )

  # 每个患者在每个条件下必须恰好一个样本
  tab <- table(m$patient, m$condition)
  if (!all(tab == 1)) {
    stop("配对不完整：每个患者在每个条件下应恰好有 1 个样本。实际分布：\n",
         paste(capture.output(print(tab)), collapse = "\n"))
  }

  # 设计矩阵必须满秩，否则 DESeq2 会报 model matrix not full rank
  mm <- model.matrix(~ patient + condition, m)
  if (qr(mm)$rank != ncol(mm)) {
    stop("设计矩阵不满秩（rank ", qr(mm)$rank, " / 列数 ", ncol(mm),
         "），检查是否有患者缺少配对样本")
  }

  m
}
