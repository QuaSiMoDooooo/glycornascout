#!/usr/bin/env Rscript
# Purpose: Fit author limma empirical-Bayes tests for paired total variants and SGID share
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop('Usage: run-variants.R WORKSPACE author|raw')
root <- normalizePath(args[1])
mode <- args[2]
input <- file.path(root, 'main/03-differential-compare/data', paste0(mode, '-variant-matrices'))
out <- file.path(root, 'main/03-differential-compare/result', paste0(mode, '-variants'))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (sg in c('hematopoietic', 'non-hematopoietic')) {
  for (test in c('total', 'sgidshare')) {
    stem <- paste(sg, test, sep = '.')
    D <- as.matrix(read.csv(file.path(input, paste0(stem, '.delta.csv.gz')), row.names = 1, check.names = FALSE))
    W <- as.matrix(read.csv(file.path(input, paste0(stem, '.weight.csv.gz')), row.names = 1, check.names = FALSE))
    stopifnot(identical(dimnames(D), dimnames(W)), all(is.finite(D)), all(is.finite(W)), nrow(D) > 0)
    col_keep <- colSums(W > 0) > 0
    D <- D[, col_keep, drop = FALSE]
    W <- W[, col_keep, drop = FALSE]
    design <- matrix(1, nrow = ncol(D), ncol = 1)
    fit <- limma::lmFit(D, design, weights = W)
    fit$Amean <- rowMeans(D)
    # limma >=3.63 changed EB fitting for unequal residual df. Use the
    # documented legacy switch to reproduce limma 3.58.1 from the paper.
    fit <- limma::eBayes(fit, trend = TRUE, legacy = TRUE)
    tt <- limma::topTable(fit, coef = 1, number = Inf, sort.by = 'none')
    result <- data.frame(chr_pos = rownames(tt), logOR = tt$logFC, t = tt$t, pvalue = tt$P.Value, padj = tt$adj.P.Val)
    threshold <- if (test == 'total') log(2) else log(1.25)
    result$hit <- !is.na(result$padj) & result$padj < .05 & result$logOR > threshold
    write.csv(result, file.path(out, paste0(stem, '.all.csv')), row.names = FALSE)
    write.csv(result[result$hit, ], file.path(out, paste0(stem, '.hits.csv')), row.names = FALSE)
    message(mode, ' ', stem, ' tested=', nrow(result), ' hits=', sum(result$hit))
  }
}
capture.output(sessionInfo(), file = file.path(out, 'session-info.txt'))
