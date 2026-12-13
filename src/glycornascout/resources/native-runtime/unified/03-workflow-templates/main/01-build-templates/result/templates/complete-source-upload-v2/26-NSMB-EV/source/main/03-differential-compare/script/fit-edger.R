#!/usr/bin/env Rscript
# Differential enrichment between Ac4ManNAz-enriched and input libraries.
#
# The published analysis used edgeR and compared pulldown with non-pulldown
# samples.  Re-running edgeR on the author count matrix with TMM
# normalization, estimateDisp(robust=TRUE) and exactTest reproduces the
# published log2 fold changes (Pearson r = 0.999998 on 1,527 uniquely named
# genes), so the same model is applied to the reproduced counts.
#
# Thresholds follow the paper: |log2FC| > 2.5 and P < 0.05.  The Fig. 2b
# workbook stores the raw exact-test P value, not an adjusted P value.
#
# Usage:
#   fit-edger.R <count-matrix.tsv> <samples.tsv> <outdir>
suppressPackageStartupMessages(library(edgeR))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop(
    "usage: fit-edger.R <count-matrix.tsv> <samples.tsv> <outdir> [norm-factors.tsv]"
  )
}
counts_file <- args[[1]]
samples_file <- args[[2]]
outdir <- args[[3]]
norm_file <- if (length(args) >= 4) args[[4]] else NULL
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

x <- read.delim(counts_file, row.names = 1, check.names = FALSE)
meta <- read.delim(samples_file, stringsAsFactors = FALSE)
if (!all(meta$sample %in% colnames(x))) {
  stop("count matrix does not contain all samples.tsv samples")
}
# Keep only sample columns; gene-matrix files also carry display_name and
# feature_class annotation columns.
x <- x[, meta$sample, drop = FALSE]
group <- factor(meta$condition, levels = c("input", "enriched"))
if (any(is.na(group))) {
  stop("condition must be input or enriched")
}

# Only features observed at least once are tested, matching the author matrix
# which contains no all-zero rows.
keep <- rowSums(x) > 0
x <- x[keep, , drop = FALSE]

d <- DGEList(counts = x, group = group)
if (is.null(norm_file)) {
  d <- calcNormFactors(d, method = "TMM")
} else {
  # Sensitivity analysis: transplant externally supplied effective library
  # sizes (for example, the author's TMM factors) onto the reproduced counts.
  norm <- read.delim(norm_file, stringsAsFactors = FALSE)
  norm <- norm[match(colnames(d), norm$sample), , drop = FALSE]
  if (any(is.na(norm$sample))) {
    stop("norm-factor file does not cover all count-matrix columns")
  }
  d$samples$norm.factors <- norm$norm_factor
}
design <- model.matrix(~group)
d <- estimateDisp(d, design, robust = TRUE)
et <- exactTest(d, pair = c("input", "enriched"))
tt <- topTags(et, n = Inf, sort.by = "none")$table

cpm <- cpm(d, log = FALSE, prior.count = 0)
result <- data.frame(
  feature_id = rownames(tt),
  log2FoldChange = tt$logFC,
  pvalue = tt$PValue,
  FDR = tt$FDR,
  logCPM = tt$logCPM,
  input_mean_cpm = rowMeans(cpm[, group == "input", drop = FALSE]),
  enriched_mean_cpm = rowMeans(cpm[, group == "enriched", drop = FALSE]),
  stringsAsFactors = FALSE
)
result$Regulation <- ifelse(
  result$log2FoldChange > 2.5 & result$pvalue < 0.05,
  "Up",
  ifelse(result$log2FoldChange < -2.5 & result$pvalue < 0.05, "Down", "no diff")
)

write.table(
  result,
  file.path(outdir, "edger-results.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

model_summary <- data.frame(
  sample = colnames(d),
  condition = as.character(group),
  lib_size = d$samples$lib.size,
  norm_factor = d$samples$norm.factors,
  stringsAsFactors = FALSE
)
write.table(
  model_summary,
  file.path(outdir, "edger-model-summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

summary_lines <- c(
  paste0("edgeR_version\t", as.character(packageVersion("edgeR"))),
  paste0("R_version\t", R.version.string),
  paste0("features_input\t", nrow(x)),
  paste0("features_tested\t", nrow(result)),
  paste0("Up_log2FC_gt_2.5_P_lt_0.05\t", sum(result$Regulation == "Up")),
  paste0("Down_log2FC_lt_-2.5_P_lt_0.05\t", sum(result$Regulation == "Down")),
  paste0("no_diff\t", sum(result$Regulation == "no diff")),
  paste0("Up_FDR_lt_0.05\t", sum(result$log2FoldChange > 2.5 & result$FDR < 0.05)),
  paste0("Down_FDR_lt_0.05\t", sum(result$log2FoldChange < -2.5 & result$FDR < 0.05))
)
writeLines(summary_lines, file.path(outdir, "edger-summary.tsv"))
cat(paste(summary_lines, collapse = "\n"), "\n")
