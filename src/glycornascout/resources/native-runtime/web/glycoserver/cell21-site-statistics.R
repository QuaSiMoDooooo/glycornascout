#!/usr/bin/env Rscript
# Purpose: Fit replicated RT-stop counts within one source-site depth stratum
# Created: 2026-12-06
# Creator: Quasimodo
# Last modified: 2026-12-07
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(script_path), "probability.R"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: cell21-site-statistics.R counts.tsv samples.tsv output.tsv")
}

counts <- as.matrix(read.delim(args[[1]], row.names = 1, check.names = FALSE))
samples <- read.delim(args[[2]])
conditions <- factor(samples$condition, levels = c("Input", "Enriched"))
if (ncol(counts) != length(conditions) || anyNA(conditions) ||
    any(table(conditions) < 2L) || any(!is.finite(samples$depth) | samples$depth <= 0)) {
  stop("The count columns must match replicated samples with positive depth")
}
if (!requireNamespace("edgeR", quietly = TRUE)) stop("edgeR is required for replicated site tests")

# Fit all observed sites. Numerical model failures use the conditional rate test in the caller.
design <- model.matrix(~conditions)
data <- edgeR::DGEList(counts, group = conditions, lib.size = samples$depth)
result <- tryCatch({
  fit <- edgeR::glmQLFit(data, design, robust = TRUE, legacy = FALSE)
  test <- stable_ql(fit, coef = 2L)
  valid <- is.finite(test$logFC) & is.finite(test$log_pvalue)
  data.frame(feature_id = rownames(test)[valid],
             model_log2fc = test$logFC[valid], p_value = test$PValue[valid], log_p_value = test$log_pvalue[valid])
}, error = function(error) {
  message("Using the exact RT-stop rate test for this stratum: ", conditionMessage(error))
  data.frame(feature_id = character(), model_log2fc = numeric(), p_value = numeric(), log_p_value = numeric())
})
write.table(result, args[[3]], sep = "\t", quote = FALSE, row.names = FALSE)
