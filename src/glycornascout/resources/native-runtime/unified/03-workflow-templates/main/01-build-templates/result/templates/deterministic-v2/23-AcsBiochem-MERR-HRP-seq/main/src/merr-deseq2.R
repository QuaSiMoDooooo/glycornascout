#!/usr/bin/env Rscript
# Purpose: Fit published small-RNA contrasts and diagnostic total-RNA contrast
# Created: 2026-10-27
# Creator: Quasimodo
# Maintainer: Quasimodo
# Last modified: 2026-10-30
# Deployment adapter: explicit sample-driven species/cohort contrasts; source model and thresholds retained
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2, args[2] %in% c('author', 'fresh'))
root <- normalizePath(args[1])
mode <- args[2]
out <- file.path(root, 'main/03-differential-compare/result')
samples <- read.delim(file.path(root, 'main/config/samples.tsv'), check.names = FALSE)
contrast_manifest <- read.delim(file.path(root, 'main/config/contrasts.tsv'), stringsAsFactors = FALSE)
contrasts <- setNames(lapply(seq_len(nrow(contrast_manifest)), function(i) {
  row <- contrast_manifest[i, ]
  c(row$species, row$cohort, row$case, row$control, row$kind)
}), contrast_manifest$name)
set.seed(20261027)
for (name in names(contrasts)) {
  spec <- contrasts[[name]]
  counts <- read.delim(file.path(out, paste0(spec[1], '.', mode, '-counts.tsv')), row.names = 1, check.names = FALSE)
  meta <- samples[samples$species == spec[1] & samples$cohort == spec[2], , drop = FALSE]
  stopifnot(nrow(meta) > 0, !anyDuplicated(meta$count_column),
            all(meta$count_column %in% colnames(counts)),
            setequal(as.character(meta$group), c(spec[3], spec[4])))
  rownames(meta) <- meta$count_column
  meta$condition <- factor(meta$group, levels = c(spec[4], spec[3]))
  counts <- as.matrix(counts[, rownames(meta), drop = FALSE])
  storage.mode(counts) <- 'integer'
  stopifnot(identical(colnames(counts), rownames(meta)), !anyNA(counts), all(counts >= 0))
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = ~ condition)
  dds <- DESeq(dds, parallel = FALSE, quiet = FALSE)
  result <- as.data.frame(results(dds, contrast = c('condition', spec[3], spec[4]), alpha = 0.05))
  result$GeneID <- rownames(result)
  result$all_zero_counts <- rowSums(counts) == 0
  if (!is.null(mcols(dds)$maxCooks)) result$max_cooks <- mcols(dds)$maxCooks
  if (spec[5] == 'total_input') {
    result$diagnostic_enriched <- !is.na(result$padj) & result$log2FoldChange > 4 & result$padj < 0.05
    result$diagnostic_depleted <- !is.na(result$padj) & result$log2FoldChange < -4 & result$padj < 0.05
    selected_n <- sum(result$diagnostic_enriched)
  } else {
    result$paper_enriched <- !is.na(result$pvalue) & result$log2FoldChange > 2 & result$pvalue < 0.05
    selected_n <- sum(result$paper_enriched)
  }
  write.table(result, file.path(out, paste0(name, '.', mode, '.deseq2.tsv')), sep = intToUtf8(9), quote = FALSE, row.names = FALSE, na = 'NA')
  norm <- as.data.frame(counts(dds, normalized = TRUE)); norm$GeneID <- rownames(norm)
  write.table(norm, file.path(out, paste0(name, '.', mode, '.normalized.tsv')), sep = intToUtf8(9), quote = FALSE, row.names = FALSE)
  size <- data.frame(sample = colnames(dds), size_factor = sizeFactors(dds))
  write.table(size, file.path(out, paste0(name, '.', mode, '.size-factors.tsv')), sep = intToUtf8(9), quote = FALSE, row.names = FALSE)
  saveRDS(dds, file.path(out, paste0(name, '.', mode, '.dds.rds')))
  cat(name, mode, 'genes', nrow(result), 'enriched', selected_n, intToUtf8(10))
}
writeLines(capture.output(sessionInfo()), file.path(out, paste0(mode, '.R-sessionInfo.txt')))
