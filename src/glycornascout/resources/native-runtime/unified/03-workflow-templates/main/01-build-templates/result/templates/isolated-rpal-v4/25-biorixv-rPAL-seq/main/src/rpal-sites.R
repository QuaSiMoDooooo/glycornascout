#!/usr/bin/env Rscript
# Purpose: Apply source limma trend and legacy paired tests to explicit rPAL site groups
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30

suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop('Usage: rpal-sites.R MATRICES OUTPUT SUPERGROUP')
input <- args[1]
out <- args[2]
sg <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
summary <- list()
for (test in c('total', 'sgidshare')) {
    stem <- paste(sg, test, sep = '.')
    D <- as.matrix(read.csv(file.path(input, paste0(stem, '.delta.csv.gz')), row.names = 1, check.names = FALSE))
    W <- as.matrix(read.csv(file.path(input, paste0(stem, '.weight.csv.gz')), row.names = 1, check.names = FALSE))
    stopifnot(identical(dimnames(D), dimnames(W)), all(is.finite(D)), all(is.finite(W)))
    # Zero eligible sites is a real filtered result, not a license to relax coverage.
    if (nrow(D) == 0L) {
        result <- data.frame(chr_pos=character(), logOR=numeric(), t=numeric(), pvalue=numeric(), padj=numeric(), hit=logical())
        summary[[test]] <- data.frame(super_group=sg, test=test, tested=0, hits=0, status='no_sites_meet_source_coverage')
    } else {
        col_keep <- colSums(W > 0) > 0
        D <- D[, col_keep, drop = FALSE]
        W <- W[, col_keep, drop = FALSE]
        design <- matrix(1, nrow = ncol(D), ncol = 1)
        fit <- limma::lmFit(D, design, weights = W)
        fit$Amean <- rowMeans(D)
        fit <- limma::eBayes(fit, trend = TRUE, legacy = TRUE)
        tt <- limma::topTable(fit, coef = 1, number = Inf, sort.by = 'none')
        result <- data.frame(chr_pos = rownames(tt), logOR = tt$logFC, t = tt$t, pvalue = tt$P.Value, padj = tt$adj.P.Val)
        threshold <- if (test == 'total') log(2) else log(1.25)
        result$hit <- !is.na(result$padj) & result$padj < .05 & result$logOR > threshold
        summary[[test]] <- data.frame(super_group=sg, test=test, tested=nrow(result), hits=sum(result$hit), status='tested')
    }
    write.csv(result, file.path(out, paste0(stem, '.all.csv')), row.names = FALSE)
    write.csv(result[result$hit, ], file.path(out, paste0(stem, '.hits.csv')), row.names = FALSE)
}
write.csv(do.call(rbind, summary), file.path(out, paste0(sg, '.summary.csv')), row.names=FALSE)
capture.output(sessionInfo(), file=file.path(out, paste0(sg, '.session-info.txt')))
