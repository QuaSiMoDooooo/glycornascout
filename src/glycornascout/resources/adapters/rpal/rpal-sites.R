#!/usr/bin/env Rscript
# Purpose: Apply source limma trend and legacy paired tests to explicit rPAL site groups
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-12-10

script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(script_path), "probability.R"))
source(file.path(dirname(script_path), "web_adapter_config.R"))
suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop('Usage: rpal-sites.R MATRICES OUTPUT SUPERGROUP')
input <- args[1]
out <- args[2]
sg <- args[3]
fold_threshold <- web_adapter_number("log2fc")
fdr_threshold <- web_adapter_number("fdr")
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
        usable <- rowSums(W > 0) >= 2L
        result <- data.frame(chr_pos = rownames(D), logOR = rowSums(D * W) / rowSums(W),
                             t = NA_real_, pvalue = NA_real_, padj = NA_real_, log_pvalue = NA_real_, log_padj = NA_real_, hit = FALSE)
        if (any(usable)) {
            columns <- colSums(W[usable, , drop = FALSE] > 0) > 0
            delta <- D[usable, columns, drop = FALSE]
            weight <- W[usable, columns, drop = FALSE]
            design <- matrix(1, nrow = ncol(delta), ncol = 1)
            fit <- limma::lmFit(delta, design, weights = weight)
            fit$Amean <- rowMeans(D[usable, colSums(W > 0) > 0, drop = FALSE])
            fit <- limma::eBayes(fit, trend = TRUE, legacy = TRUE)
            tt <- limma::topTable(fit, coef = 1, number = Inf, sort.by = 'none')
            result[usable, c('logOR', 't', 'pvalue', 'padj')] <- tt[, c('logFC', 't', 'P.Value', 'adj.P.Val')]
            result$log_pvalue[usable] <- log(2) + pt(-abs(fit$t[, 1]), fit$df.total, log.p = TRUE)
            result$log_padj[usable] <- log_bh(result$log_pvalue[usable])
        }
        threshold <- if (test == 'total') fold_threshold else log1p(fold_threshold / 2)
        result$hit <- !is.na(result$padj) & result$padj < fdr_threshold & result$logOR > threshold
        status <- if (all(usable)) 'tested' else if (any(usable)) 'tested_and_descriptive' else 'descriptive'
        summary[[test]] <- data.frame(super_group=sg, test=test, tested=sum(usable), hits=sum(result$hit), status=status)
    }
    write.csv(probability_columns(result, c("pvalue", "padj")), file.path(out, paste0(stem, '.all.csv')), row.names = FALSE)
    write.csv(probability_columns(result[result$hit, ], c("pvalue", "padj")), file.path(out, paste0(stem, '.hits.csv')), row.names = FALSE)
}
write.csv(do.call(rbind, summary), file.path(out, paste0(sg, '.summary.csv')), row.names=FALSE)
capture.output(sessionInfo(), file=file.path(out, paste0(sg, '.session-info.txt')))
