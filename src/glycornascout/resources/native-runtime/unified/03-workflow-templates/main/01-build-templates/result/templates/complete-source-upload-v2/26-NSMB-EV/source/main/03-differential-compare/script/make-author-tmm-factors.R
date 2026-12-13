#!/usr/bin/env Rscript
# Compute the author count matrix's TMM effective library sizes.
#
# Usage:
#   make-author-tmm-factors.R <author-count-matrix.tsv.gz> <out.tsv>
#
# Output columns: sample, lib_size, norm_factor, effective
# where effective = lib_size * norm_factor.  These values are used by
# make-author-norm-factors.py for the author-normalized DE sensitivity.
suppressPackageStartupMessages(library(edgeR))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("usage: make-author-tmm-factors.R <author-count-matrix.tsv.gz> <out.tsv>")
}
counts_file <- args[[1]]
out_file <- args[[2]]

m <- read.delim(gzfile(counts_file), row.names = 1, check.names = FALSE)
group <- factor(
  ifelse(grepl("^enriched", colnames(m)), "enriched", "input"),
  levels = c("input", "enriched")
)
d <- DGEList(counts = as.matrix(m), group = group)
d <- calcNormFactors(d, method = "TMM")
out <- data.frame(
  sample = colnames(m),
  lib_size = d$samples$lib.size,
  norm_factor = d$samples$norm.factors,
  effective = d$samples$lib.size * d$samples$norm.factors,
  stringsAsFactors = FALSE
)
write.table(out, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat(paste0("wrote ", out_file, ": ", nrow(out), " samples\n"))
