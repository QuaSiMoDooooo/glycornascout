#!/usr/bin/env Rscript
# Purpose: 14x14 correlation between from-FASTQ PBMC counts and author count files,
#          to test whether GEO sample labels match the actual libraries.
# Usage: 17_pbmc_count_correlation.R <workdir>
# Created: 2026-10-28

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
W <- if (length(args) >= 1) args[[1]] else getwd()
outdir <- file.path(W, "results", "comparison", "pbmc_count_correlation")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

meta <- fread(file.path(W, "metadata", "pbmc_samples.tsv"))
read_fc <- function(path) {
  first <- readLines(path, n = 1L)
  skip <- if (grepl("^# Program:featureCounts", first)) 1L else 0L
  if (grepl("\\.gz$", path)) {
    x <- fread(cmd = paste("zcat", shQuote(path)), skip = skip, sep = "\t",
               header = TRUE, quote = "", showProgress = FALSE)
  } else {
    x <- fread(path, skip = skip, sep = "\t", header = TRUE, quote = "", showProgress = FALSE)
  }
  data.table(gene = sub("\\..*$", "", as.character(x[[1]])),
             count = as.numeric(x[[ncol(x)]]))
}

our <- lapply(meta$sample, function(s) {
  read_fc(file.path(W, "results", "pbmc", "counts", paste0(s, ".v29.featureCounts.txt")))
})
names(our) <- meta$sample
auth <- lapply(meta$sample, function(s) read_fc(meta[match(s, sample), counts_file]))
names(auth) <- meta$sample

cpm <- function(x) {
  x[, cpm := count / sum(count) * 1e6]
  x
}
our <- lapply(our, cpm)
auth <- lapply(auth, cpm)

mat <- matrix(NA_real_, length(our), length(auth),
              dimnames = list(paste0("FASTQ:", names(our)), paste0("author:", names(auth))))
for (i in seq_along(our)) {
  for (j in seq_along(auth)) {
    m <- merge(our[[i]][, .(gene, our_cpm = cpm)],
               auth[[j]][, .(gene, auth_cpm = cpm)], by = "gene")
    mat[i, j] <- cor(log2(m$our_cpm + 1), log2(m$auth_cpm + 1), method = "pearson")
  }
}
write.table(mat, file.path(outdir, "correlation_matrix.tsv"), sep = "\t", quote = FALSE)

long <- as.data.table(as.table(mat))
setnames(long, c("fastq_sample", "author_sample", "pearson_log2cpm"))
long[, fastq_sample := sub("^FASTQ:", "", fastq_sample)]
long[, author_sample := sub("^author:", "", author_sample)]
fwrite(long, file.path(outdir, "correlation_long.tsv"), sep = "\t")

best <- long[order(fastq_sample, -pearson_log2cpm), .SD[1], by = fastq_sample]
fwrite(best, file.path(outdir, "best_author_match.tsv"), sep = "\t")

p <- ggplot(long, aes(x = author_sample, y = fastq_sample, fill = pearson_log2cpm)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", pearson_log2cpm)), size = 2.2) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       midpoint = 0.9, limits = c(0.5, 1)) +
  labs(x = "GEO author count file", y = "from-FASTQ sample",
       title = "PBMC counts: author vs from-FASTQ (Pearson log2 CPM)") +
  theme_bw(base_size = 8) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave(file.path(outdir, "fig_pbmc_count_correlation.png"), p, width = 8, height = 6.5, dpi = 170)

cat("=== best author match per FASTQ sample ===\n")
print(best)
cat("\n=== diagonal ===\n")
diag_vals <- data.table(sample = rownames(mat), diagonal = diag(mat))
diag_vals[, best := apply(mat, 1, max)]
diag_vals[, best_sample := colnames(mat)[apply(mat, 1, which.max)]]
print(diag_vals)
