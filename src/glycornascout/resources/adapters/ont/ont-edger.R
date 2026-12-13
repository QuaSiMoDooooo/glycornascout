#!/usr/bin/env Rscript
# Purpose: Apply the ONT source edgeR model to configured species and material groups
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-12-10
# Statistical operations follow main/03-compare/script/run_edger.R verbatim.
# Only material iteration is generalized from three human materials to metadata.
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(script_path), "probability.R"))
source(file.path(dirname(script_path), "web_adapter_config.R"))
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop('Usage: ont-edger.R samples.tsv transcript_counts.tsv gene_counts.tsv output_dir')
samples <- read.delim(args[1], check.names = FALSE, stringsAsFactors = FALSE)
outdir <- args[4]
minimum_count <- web_adapter_integer("min_count")
fold_threshold <- web_adapter_number("log2fc")
fdr_threshold <- web_adapter_number("fdr")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261026)
run_comparison <- function(filename, level, material, filter_mode) {
  tab <- read.delim(filename, check.names = FALSE, stringsAsFactors = FALSE)
  design <- samples[samples$cell_material == material, , drop = FALSE]
  group <- factor(design$label_capture, levels = c('negCtrl', 'IP'))
  stopifnot(!anyNA(group), all(table(group) >= 1), !anyDuplicated(tab$feature_id))
  counts <- as.matrix(tab[, design$run_accession, drop = FALSE])
  storage.mode(counts) <- 'double'
  stopifnot(all(is.finite(counts)), all(counts >= 0))
  rownames(counts) <- tab$feature_id
  y <- DGEList(counts, group = group)
  if (filter_mode == 'nonzero') {
    keep <- rowSums(counts) > 0
  } else {
    keep <- filterByExpr(
      y,
      group = group,
      min.count = minimum_count,
      min.total.count = 0.75 * ncol(counts)
    )
  }
  y <- y[keep, , keep.lib.sizes = FALSE]
  model_estimable <- length(group) - nlevels(group) >= 2
  normalized <- tryCatch(
    calcNormFactors(y, method = 'TMM'),
    error = function(error) {
      message('ONT TMM normalization unavailable; using library-size CPM: ',
              conditionMessage(error))
      y
    }
  )
  fit <- if (model_estimable) tryCatch({
    model <- estimateDisp(normalized, design = model.matrix(~group), robust = TRUE)
    table <- stable_exact(model, pair = c('negCtrl', 'IP'))
    list(y = model, result = table, dispersion = model$common.dispersion)
  }, error = function(error) {
    message('ONT edgeR model unavailable; returning descriptive effects: ',
            conditionMessage(error))
    NULL
  }) else NULL
  if (is.null(fit)) {
    y <- normalized
    logcpm <- cpm(y, log = TRUE, prior.count = 0.125)
    control <- group == 'negCtrl'
    capture <- group == 'IP'
    result <- data.frame(
      logFC = rowMeans(logcpm[, capture, drop = FALSE]) -
              rowMeans(logcpm[, control, drop = FALSE]),
      logCPM = rowMeans(logcpm),
      PValue = NA_real_,
      FDR = NA_real_
    )
    dispersion <- NA_real_
  } else {
    y <- fit$y
    result <- fit$result
    dispersion <- fit$dispersion
  }
  result$feature_id <- rownames(result)
  idx <- match(result$feature_id, tab$feature_id)
  result$gene_id <- if ('gene_id' %in% names(tab)) tab$gene_id[idx] else tab$feature_id[idx]
  result$gene_name <- tab$gene_name[idx]
  result <- result[, c('feature_id', 'gene_id', 'gene_name', 'logFC', 'logCPM', 'PValue', 'FDR', intersect(c('log_PValue', 'log_FDR'), names(result)))]
  result <- result[order(-result$logFC), ]
  prefix <- paste(level, material, filter_mode, sep = '_')
  write.table(probability_columns(result, c("PValue", "FDR")), file.path(outdir, paste0('edgeR_', prefix, '.tsv')), sep = '\t', quote = FALSE, row.names = FALSE)
  norm <- data.frame(run_accession = colnames(y), group = as.character(group), lib_size = y$samples$lib.size,
                     TMM_factor = y$samples$norm.factors, effective_lib_size = y$samples$lib.size * y$samples$norm.factors)
  write.table(norm, file.path(outdir, paste0('TMM_', prefix, '.tsv')), sep = '\t', quote = FALSE, row.names = FALSE)
  normalized <- data.frame(feature_id = rownames(y), cpm(y, log = TRUE, prior.count = 0.125), check.names = FALSE)
  write.table(normalized, file.path(outdir, paste0('logCPM_', prefix, '.tsv')), sep = '\t', quote = FALSE, row.names = FALSE)
  data.frame(level = level, material = material, filter = filter_mode, tested = nrow(result),
             common_dispersion = dispersion,
             log2FC_gt_threshold = sum(result$logFC > fold_threshold),
             log2FC_gt_threshold_minus1 = sum(result$logFC > fold_threshold - 1),
             FDR_lt_threshold_log2FC_gt_threshold = sum(
               result$logFC > fold_threshold & result$FDR < fdr_threshold
             ))
}
summary <- list()
for (level in c('transcript', 'gene', 'label')) {
  filename <- if (level == 'transcript') args[2] else if (level == 'gene') args[3] else file.path(dirname(args[3]), 'label_numreads.tsv')
  for (material in unique(samples$cell_material)) {
    for (filter_mode in c('nonzero', 'filterByExpr')) {
      summary[[length(summary) + 1L]] <- run_comparison(filename, level, material, filter_mode)
    }
  }
}
write.table(do.call(rbind, summary), file.path(outdir, 'edgeR_summary.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
capture.output(sessionInfo(), file = file.path(outdir, 'R_sessionInfo.txt'))
