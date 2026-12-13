#!/usr/bin/env Rscript
# Purpose: DESeq2 test-vs-control analysis for one Surface-FISHseq comparison.
#          Reports a grid of normalized-count filters because the paper's
#          "normalized counts <= 5 were excluded" is not fully specified.
# Usage: 10_deseq2_pbmc.R <sample_manifest.tsv> <comparison> <out_prefix> [alpha] [design]
# Created: 2026-10-28

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: 10_deseq2_pbmc.R <manifest> <comparison> <out_prefix> [alpha] [design]")
manifest_file <- args[[1]]
comparison <- args[[2]]
out_prefix <- args[[3]]
alpha <- if (length(args) >= 4) as.numeric(args[[4]]) else 0.15
design_formula <- if (length(args) >= 5) args[[5]] else "~condition"

manifest <- read.delim(manifest_file, stringsAsFactors = FALSE, check.names = FALSE)
manifest <- manifest[manifest$comparison == comparison, , drop = FALSE]
if (nrow(manifest) == 0) stop("no samples for comparison: ", comparison)
if (!all(c("sample", "counts_file", "condition") %in% names(manifest)))
  stop("manifest must contain sample, counts_file, condition")
manifest$condition <- factor(manifest$condition, levels = c("Control", "Test"))
if (any(table(manifest$condition) == 0)) stop("both Test and Control are required")
if (!"donor" %in% names(manifest)) manifest$donor <- "donor1"

read_featurecounts <- function(path) {
  if (!file.exists(path)) stop("missing count file: ", path)
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  first <- readLines(con, n = 1L)
  close(con)
  if (grepl("^# Program:featureCounts", first)) {
    x <- read.delim(path, skip = 1, check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  }
  data.frame(gene = as.character(x[[1]]), count = as.numeric(x[[ncol(x)]]),
             stringsAsFactors = FALSE)
}

counts_list <- lapply(manifest$counts_file, read_featurecounts)
genes <- counts_list[[1]]$gene
for (i in seq_along(counts_list)) {
  if (!identical(counts_list[[i]]$gene, genes))
    stop("gene order/identity differs in ", manifest$counts_file[[i]])
}
count_matrix <- do.call(cbind, lapply(counts_list, `[[`, "count"))
colnames(count_matrix) <- manifest$sample
rownames(count_matrix) <- genes
if (any(count_matrix < 0) || any(count_matrix != floor(count_matrix)))
  stop("counts must be non-negative integers")
storage.mode(count_matrix) <- "integer"

coldata <- data.frame(
  sample = manifest$sample,
  condition = manifest$condition,
  donor = factor(manifest$donor),
  stringsAsFactors = FALSE
)
rownames(coldata) <- coldata$sample
if (design_formula == "~donor+condition" && nlevels(coldata$donor) < 2) {
  design_formula <- "~condition"
}

dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = coldata,
                              design = as.formula(design_formula))
dds <- DESeq(dds, quiet = TRUE)
norm <- counts(dds, normalized = TRUE)
res <- results(dds, contrast = c("condition", "Test", "Control"), alpha = alpha)
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df$mean_normalized_count <- rowMeans(norm)
res_df$max_normalized_count <- apply(norm, 1, max)
res_df$min_normalized_count <- apply(norm, 1, min)

write.table(res_df, paste0(out_prefix, "_DESeq2_all.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(data.frame(gene = rownames(norm), norm, check.names = FALSE),
            paste0(out_prefix, "_normalized_counts.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

filters <- list(
  none = rep(TRUE, nrow(norm)),
  mean_gt5 = rowMeans(norm) > 5,
  max_gt5 = apply(norm, 1, max) > 5,
  min_gt5 = apply(norm, 1, min) > 5
)
grid_rows <- list()
for (fname in names(filters)) {
  keep <- filters[[fname]] & !is.na(res_df$padj)
  up <- keep & res_df$padj < alpha & res_df$log2FoldChange > 1
  down <- keep & res_df$padj < alpha & res_df$log2FoldChange < -1
  both <- keep & res_df$padj < alpha & abs(res_df$log2FoldChange) > 1
  grid_rows[[fname]] <- data.frame(
    comparison = comparison, filter = fname, design = design_formula,
    alpha = alpha, genes_tested = sum(keep), up_fc_gt2 = sum(up),
    down_fc_gt2 = sum(down), both_directions_fc_gt2 = sum(both),
    stringsAsFactors = FALSE
  )
}
grid <- do.call(rbind, grid_rows)
write.table(grid, paste0(out_prefix, "_filter_grid.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
print(grid, row.names = FALSE)

writeLines(capture.output(sessionInfo()), paste0(out_prefix, "_sessionInfo.txt"))
