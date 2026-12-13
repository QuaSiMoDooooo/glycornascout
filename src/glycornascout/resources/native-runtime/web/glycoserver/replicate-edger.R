#!/usr/bin/env Rscript
# Purpose: Fit EV enrichment with independent libraries and a descriptive fallback
# Created: 2026-12-04
# Creator: Quasimodo
# Last modified: 2026-12-07
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(script_path), "probability.R"))
suppressPackageStartupMessages(library(edgeR))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("usage: replicate-edger.R <count-matrix.tsv> <samples.tsv> <outdir>")
}
counts_file <- args[[1]]
samples_file <- args[[2]]
outdir <- args[[3]]
fold_threshold <- if (length(args) >= 4L) as.numeric(args[[4]]) else 2.5
p_threshold <- if (length(args) >= 5L) as.numeric(args[[5]]) else 0.05
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

x <- read.delim(counts_file, row.names = 1, check.names = FALSE)
meta <- read.delim(samples_file, stringsAsFactors = FALSE)
meta <- meta[match(colnames(x), meta$sample), , drop = FALSE]
if (any(is.na(meta$sample))) stop("count matrix columns do not match samples.tsv")
group <- factor(meta$condition, levels = c("input", "enriched"))
if (any(is.na(group))) stop("condition must be input or enriched")

keep <- rowSums(x) > 0
x <- x[keep, , drop = FALSE]
d <- DGEList(counts = x, group = group)
d <- calcNormFactors(d, method = "TMM")
cpm <- cpm(d, log = FALSE, prior.count = 0)

estimable <- length(group) - nlevels(group) >= 2
fit <- if (estimable) {
  tryCatch({
    design <- model.matrix(~group)
    fitted <- estimateDisp(d, design, robust = TRUE)
    tt <- stable_exact(fitted, pair = c("input", "enriched"))
    data.frame(
      feature_id = rownames(tt),
      log2FoldChange = tt$logFC,
      pvalue = tt$PValue,
      FDR = tt$FDR,
      log_pvalue = tt$log_PValue,
      log_FDR = tt$log_FDR,
      logCPM = tt$logCPM,
      input_mean_cpm = rowMeans(cpm[, group == "input", drop = FALSE]),
      enriched_mean_cpm = rowMeans(cpm[, group == "enriched", drop = FALSE]),
      model_status = "statistical",
      stringsAsFactors = FALSE
    )
  }, error = function(error) {
    message("edgeR model unavailable; returning descriptive effects: ", conditionMessage(error))
    NULL
  })
} else {
  NULL
}
if (is.null(fit)) {
  input_mean <- rowMeans(cpm[, group == "input", drop = FALSE])
  enriched_mean <- rowMeans(cpm[, group == "enriched", drop = FALSE])
  result <- data.frame(
    feature_id = rownames(cpm),
    log2FoldChange = log2(enriched_mean + 0.5) - log2(input_mean + 0.5),
    pvalue = NA_real_,
    FDR = NA_real_,
    logCPM = rowMeans(log2(cpm + 0.125)),
    input_mean_cpm = input_mean,
    enriched_mean_cpm = enriched_mean,
    model_status = "descriptive",
    stringsAsFactors = FALSE
  )
} else {
  result <- fit
}
result$Regulation <- ifelse(
  result$log2FoldChange > fold_threshold & result$pvalue < p_threshold,
  "Up",
  ifelse(result$log2FoldChange < -fold_threshold & result$pvalue < p_threshold, "Down", "no diff")
)
write.table(probability_columns(result, c("pvalue", "FDR")), file.path(outdir, "edger-results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

model_summary <- data.frame(
  sample = colnames(d),
  condition = as.character(group),
  lib_size = d$samples$lib.size,
  norm_factor = d$samples$norm.factors,
  stringsAsFactors = FALSE
)
write.table(model_summary, file.path(outdir, "edger-model-summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

summary_lines <- c(
  paste0("edgeR_version\t", as.character(packageVersion("edgeR"))),
  paste0("R_version\t", R.version.string),
  paste0("features_input\t", nrow(x)),
  paste0("features_tested\t", nrow(result)),
  paste0("model_status\t", result$model_status[[1]]),
  paste0("Up_passed_thresholds\t", sum(result$Regulation == "Up", na.rm = TRUE)),
  paste0("Down_passed_thresholds\t", sum(result$Regulation == "Down", na.rm = TRUE)),
  paste0("no_diff\t", sum(result$Regulation == "no diff")),
  paste0("Up_FDR_lt_0.05\t", sum(result$log2FoldChange > 2.5 & result$FDR < 0.05)),
  paste0("Down_FDR_lt_0.05\t", sum(result$log2FoldChange < -2.5 & result$FDR < 0.05))
)
writeLines(summary_lines, file.path(outdir, "edger-summary.tsv"))
