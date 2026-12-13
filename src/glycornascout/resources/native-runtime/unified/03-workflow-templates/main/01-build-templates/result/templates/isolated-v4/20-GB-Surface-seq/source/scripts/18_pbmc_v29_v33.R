#!/usr/bin/env Rscript
# Purpose: compare PBMC DESeq2 results obtained with GENCODE v29 (author) and v33 (paper).
# Usage: 18_pbmc_v29_v33.R <workdir>
# Created: 2026-10-28

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
W <- if (length(args) >= 1) args[[1]] else getwd()
outdir <- file.path(W, "results", "comparison", "pbmc_annotation")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

comparisons <- c("Membrane", "FACS", "Psoralen")
rows <- list()
for (cmp in comparisons) {
  v29 <- fread(file.path(W, "results", "deseq2", "pbmc_raw", paste0(cmp, "_v29_DESeq2_all.tsv")))
  v33 <- fread(file.path(W, "results", "deseq2", "pbmc_raw", paste0(cmp, "_v33_DESeq2_all.tsv")))
  v29[, gene_key := sub("\\..*$", "", gene)]
  v33[, gene_key := sub("\\..*$", "", gene)]
  m <- merge(v29[, .(gene_key, lfc29 = log2FoldChange, padj29 = padj)],
             v33[, .(gene_key, lfc33 = log2FoldChange, padj33 = padj)], by = "gene_key")
  ok <- m[is.finite(lfc29) & is.finite(lfc33)]
  sig29 <- m[!is.na(padj29) & padj29 < 0.15 & lfc29 > 1, gene_key]
  sig33 <- m[!is.na(padj33) & padj33 < 0.15 & lfc33 > 1, gene_key]
  rows[[cmp]] <- data.table(
    comparison = cmp,
    genes_v29 = nrow(v29),
    genes_v33 = nrow(v33),
    shared_gene_ids = nrow(m),
    pearson_log2FC = cor(ok$lfc29, ok$lfc33, method = "pearson"),
    spearman_log2FC = cor(ok$lfc29, ok$lfc33, method = "spearman"),
    sig_up_v29 = length(sig29),
    sig_up_v33 = length(sig33),
    sig_up_overlap = length(intersect(sig29, sig33)),
    sig_up_jaccard = length(intersect(sig29, sig33)) / length(union(sig29, sig33))
  )
}
res <- rbindlist(rows)
fwrite(res, file.path(outdir, "v29_vs_v33_DE.tsv"), sep = "\t")
print(res)
