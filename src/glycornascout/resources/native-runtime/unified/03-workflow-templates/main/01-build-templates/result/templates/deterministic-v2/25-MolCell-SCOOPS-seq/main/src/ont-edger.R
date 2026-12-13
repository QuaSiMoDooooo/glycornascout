#!/usr/bin/env Rscript
# Purpose: Apply the ONT source edgeR model to configured species and material groups
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
# Statistical operations follow main/03-compare/script/run_edger.R verbatim.
# Only material iteration is generalized from three human materials to metadata.
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop('Usage: ont-edger.R samples.tsv transcript_counts.tsv gene_counts.tsv output_dir')
samples <- read.delim(args[1], check.names = FALSE, stringsAsFactors = FALSE)
outdir <- args[4]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261026)
run_comparison <- function(filename, level, material, filter_mode) {
  tab <- read.delim(filename, check.names = FALSE, stringsAsFactors = FALSE)
  design <- samples[samples$cell_material == material, , drop = FALSE]
  group <- factor(design$label_capture, levels = c('negCtrl', 'IP'))
  stopifnot(!anyNA(group), all(table(group) >= 2), !anyDuplicated(tab$feature_id))
  counts <- as.matrix(tab[, design$run_accession, drop = FALSE])
  storage.mode(counts) <- 'double'
  stopifnot(all(is.finite(counts)), all(counts >= 0))
  rownames(counts) <- tab$feature_id
  y <- DGEList(counts, group = group)
  if (filter_mode == 'nonzero') {
    keep <- rowSums(counts) > 0
  } else {
    keep <- filterByExpr(y, group = group, min.count = 1, min.total.count = 3)
  }
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = 'TMM')
  y <- estimateDisp(y, design = model.matrix(~group), robust = TRUE)
  test <- exactTest(y, pair = c('negCtrl', 'IP'))
  result <- topTags(test, n = Inf, sort.by = 'none')$table
  result$feature_id <- rownames(result)
  idx <- match(result$feature_id, tab$feature_id)
  result$gene_id <- if ('gene_id' %in% names(tab)) tab$gene_id[idx] else tab$feature_id[idx]
  result$gene_name <- tab$gene_name[idx]
  result <- result[, c('feature_id', 'gene_id', 'gene_name', 'logFC', 'logCPM', 'PValue', 'FDR')]
  result <- result[order(-result$logFC), ]
  prefix <- paste(level, material, filter_mode, sep = '_')
  write.table(result, file.path(outdir, paste0('edgeR_', prefix, '.tsv')), sep = '\t', quote = FALSE, row.names = FALSE)
  norm <- data.frame(run_accession = colnames(y), group = as.character(group), lib_size = y$samples$lib.size,
                     TMM_factor = y$samples$norm.factors, effective_lib_size = y$samples$lib.size * y$samples$norm.factors)
  write.table(norm, file.path(outdir, paste0('TMM_', prefix, '.tsv')), sep = '\t', quote = FALSE, row.names = FALSE)
  normalized <- data.frame(feature_id = rownames(y), cpm(y, log = TRUE, prior.count = 0.125), check.names = FALSE)
  write.table(normalized, file.path(outdir, paste0('logCPM_', prefix, '.tsv')), sep = '\t', quote = FALSE, row.names = FALSE)
  data.frame(level = level, material = material, filter = filter_mode, tested = nrow(result),
             common_dispersion = y$common.dispersion, log2FC_gt4 = sum(result$logFC > 4),
             log2FC_gt3 = sum(result$logFC > 3), FDR_lt0.05_log2FC_gt4 = sum(result$logFC > 4 & result$FDR < 0.05))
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
