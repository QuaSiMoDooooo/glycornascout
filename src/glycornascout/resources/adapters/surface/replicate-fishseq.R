#!/usr/bin/env Rscript
# Purpose: Fit Surface-FISHseq with independent libraries and a descriptive fallback
# Created: 2026-12-04
# Creator: Quasimodo
# Last modified: 2026-12-10
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(script_path), "probability.R"))
source(file.path(dirname(script_path), "web_adapter_config.R"))
suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("usage: replicate-fishseq.R <manifest> <comparison> <out_prefix>")
}
manifest_file <- args[[1]]
comparison <- args[[2]]
out_prefix <- args[[3]]
alpha <- web_adapter_number("pbmc_alpha")
minimum_log2fc <- web_adapter_number("pbmc_log2fc")

manifest <- read.delim(manifest_file, stringsAsFactors = FALSE, check.names = FALSE)
manifest <- manifest[manifest$comparison == comparison, , drop = FALSE]
if (nrow(manifest) == 0) stop("no samples for comparison: ", comparison)
if (!all(c("sample", "counts_file", "condition") %in% names(manifest))) {
  stop("manifest must contain sample, counts_file, condition")
}
manifest$condition <- factor(manifest$condition, levels = c("Control", "Test"))
if (any(table(manifest$condition) == 0)) stop("both Test and Control are required")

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
  if (!identical(counts_list[[i]]$gene, genes)) {
    stop("gene order/identity differs in ", manifest$counts_file[[i]])
  }
}
count_matrix <- do.call(cbind, lapply(counts_list, `[[`, "count"))
colnames(count_matrix) <- manifest$sample
rownames(count_matrix) <- genes
if (any(count_matrix < 0) || any(count_matrix != floor(count_matrix))) {
  stop("counts must be non-negative integers")
}
storage.mode(count_matrix) <- "integer"

coldata <- data.frame(sample = manifest$sample, condition = manifest$condition,
                      stringsAsFactors = FALSE)
rownames(coldata) <- coldata$sample
dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = coldata,
                              design = ~ condition)
estimable <- nrow(coldata) - nlevels(droplevels(coldata$condition)) >= 2
fit <- if (estimable) {
  tryCatch({
    fitted <- DESeq(dds, quiet = TRUE)
    normalized <- counts(fitted, normalized = TRUE)
    res <- results(fitted, contrast = c("condition", "Test", "Control"), alpha = alpha)
    res_df <- stable_deseq(res)
    res_df$model_status <- "statistical"
    list(dds = fitted, norm = normalized, result = res_df)
  }, error = function(error) {
    message("DESeq2 model unavailable; returning descriptive effects: ",
            conditionMessage(error))
    NULL
  })
} else {
  NULL
}
if (is.null(fit)) {
  dds <- estimateSizeFactors(dds)
  norm <- counts(dds, normalized = TRUE)
  control <- rowMeans(norm[, coldata$condition == "Control", drop = FALSE])
  test <- rowMeans(norm[, coldata$condition == "Test", drop = FALSE])
  res_df <- data.frame(
    baseMean = rowMeans(norm),
    log2FoldChange = log2(test + 0.5) - log2(control + 0.5),
    lfcSE = NA_real_, stat = NA_real_, pvalue = NA_real_, padj = NA_real_,
    row.names = rownames(norm)
  )
  res_df$model_status <- "descriptive"
} else {
  dds <- fit$dds
  norm <- fit$norm
  res_df <- fit$result
}
res_df$gene <- rownames(res_df)
res_df$mean_normalized_count <- rowMeans(norm)
res_df$max_normalized_count <- apply(norm, 1, max)
res_df$min_normalized_count <- apply(norm, 1, min)

write.table(probability_columns(res_df, c("pvalue", "padj")), paste0(out_prefix, "_DESeq2_all.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE, na = "NA")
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
for (name in names(filters)) {
  keep <- filters[[name]] & !is.na(res_df$padj)
  up <- keep & res_df$padj < alpha & res_df$log2FoldChange > minimum_log2fc
  down <- keep & res_df$padj < alpha & res_df$log2FoldChange < -minimum_log2fc
  both <- keep & res_df$padj < alpha & abs(res_df$log2FoldChange) > minimum_log2fc
  grid_rows[[name]] <- data.frame(
    comparison = comparison, filter = name, alpha = alpha,
    model_status = res_df$model_status[[1]], genes_tested = sum(keep),
    up_padj_and_fc = sum(up), down_padj_and_fc = sum(down),
    both_directions_padj_and_fc = sum(both), stringsAsFactors = FALSE
  )
}
write.table(do.call(rbind, grid_rows), paste0(out_prefix, "_filter_grid.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), paste0(out_prefix, "_sessionInfo.txt"))
