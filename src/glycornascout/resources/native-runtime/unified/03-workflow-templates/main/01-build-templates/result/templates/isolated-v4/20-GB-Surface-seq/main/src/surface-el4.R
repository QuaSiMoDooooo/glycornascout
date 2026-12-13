#!/usr/bin/env Rscript
# Purpose: EL4 Surface-seq DESeq2 (B vs A), lncRNA candidates and lncRNA CPM.
# Usage: 06_deseq2_el4.R <manifest.tsv> <gtf> <out_prefix> <alpha>
#   manifest columns: sample, variation, counts_file
# Created: 2026-10-28
# Creator: Unknown
# Maintainer: Quasimodo
# Last modified: 2026-10-30
# Deployment adapter: gene_biotype fallback for absent gene_type; attribute values and source statistics unchanged

suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("usage: 06_deseq2_el4.R <manifest> <gtf> <out_prefix> <alpha>")
manifest_file <- args[[1]]
gtf_file <- args[[2]]
out_prefix <- args[[3]]
alpha <- as.numeric(args[[4]])

manifest <- read.delim(manifest_file, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("sample", "variation", "counts_file") %in% names(manifest)))
manifest$variation <- factor(manifest$variation, levels = c("A", "B"))
if (any(table(manifest$variation) < 2)) stop("need >=2 libraries per variation")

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
  data.frame(gene_id = as.character(x[[1]]), count = as.numeric(x[[ncol(x)]]),
             stringsAsFactors = FALSE)
}

counts_list <- lapply(manifest$counts_file, read_featurecounts)
genes <- counts_list[[1]]$gene_id
for (i in seq_along(counts_list)) {
  if (!identical(counts_list[[i]]$gene_id, genes))
    stop("gene order/identity differs in ", manifest$counts_file[[i]])
}
mat <- do.call(cbind, lapply(counts_list, `[[`, "count"))
rownames(mat) <- genes
colnames(mat) <- manifest$sample
storage.mode(mat) <- "integer"

coldata <- data.frame(variation = manifest$variation, row.names = manifest$sample)
dds <- DESeqDataSetFromMatrix(countData = mat, colData = coldata, design = ~ variation)
dds <- DESeq(dds, quiet = TRUE)
norm <- counts(dds, normalized = TRUE)

res <- results(dds, contrast = c("variation", "B", "A"), alpha = alpha)
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

# gene metadata from GENCODE GTF (gene records)
gtf <- fread(gtf_file, sep = "\t", header = FALSE,
             select = c(1, 3, 9), col.names = c("chr", "feature", "attr"),
             quote = "", showProgress = FALSE)
gtf <- gtf[feature == "gene"]
extract_attr <- function(x, key) {
  m <- regexec(paste0(key, ' "([^"]+)"'), x)
  v <- regmatches(x, m)
  vapply(v, function(z) if (length(z) >= 2) z[[2]] else NA_character_, character(1))
}
gene_meta <- data.frame(
  gene_id = extract_attr(gtf$attr, "gene_id"),
  gene_name = extract_attr(gtf$attr, "gene_name"),
  gene_type = extract_attr(gtf$attr, "gene_type"),
  stringsAsFactors = FALSE
)
gene_meta$gene_type_source <- ifelse(is.na(gene_meta$gene_type), NA_character_, "gene_type")
missing_type <- is.na(gene_meta$gene_type) | gene_meta$gene_type == ""
biotype <- extract_attr(gtf$attr, "gene_biotype")
use_biotype <- missing_type & !is.na(biotype) & biotype != ""
gene_meta$gene_type[use_biotype] <- biotype[use_biotype]
gene_meta$gene_type_source[use_biotype] <- "gene_biotype"
gene_meta <- gene_meta[!duplicated(gene_meta$gene_id), ]
write.table(gene_meta[, c("gene_id", "gene_type", "gene_type_source")],
            paste0(out_prefix, "_annotation-attribute-map.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE, na = "NA")
res_out <- merge(res_df, gene_meta, by = "gene_id", all.x = TRUE, sort = FALSE)
res_out <- res_out[order(res_out$padj, na.last = TRUE),
                   c("gene_id", "gene_name", "gene_type", "baseMean", "log2FoldChange",
                     "lfcSE", "stat", "pvalue", "padj")]

write.table(res_out, paste0(out_prefix, "_DESeq2.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

lncrna <- res_out[!is.na(res_out$gene_type) & res_out$gene_type == "lncRNA" &
                  !is.na(res_out$padj) & res_out$padj < 0.05 &
                  res_out$log2FoldChange > 1, ]
write.table(lncrna, paste0(out_prefix, "_B_enriched_lncRNA.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

all_enriched <- res_out[!is.na(res_out$padj) & res_out$padj < 0.05 &
                        res_out$log2FoldChange > 1, ]
write.table(all_enriched, paste0(out_prefix, "_B_enriched_all.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# DESeq2-normalized CPM (same convention as the dataset README)
cpm <- sweep(norm, 2, colSums(norm), "/") * 1e6
cpm_df <- data.frame(gene_id = rownames(cpm), cpm, check.names = FALSE)
write.table(cpm_df, paste0(out_prefix, "_all_gene_CPM.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

lnc_ids <- gene_meta$gene_id[!is.na(gene_meta$gene_type) & gene_meta$gene_type == "lncRNA"]
lnc_cpm <- cpm_df[cpm_df$gene_id %in% lnc_ids, , drop = FALSE]
lnc_cpm <- merge(lnc_cpm, gene_meta, by = "gene_id", all.x = TRUE, sort = FALSE)
sample_cols <- manifest$sample
gt2 <- as.data.frame(lnc_cpm[, sample_cols, drop = FALSE] > 2)
lnc_cpm$n_samples_CPM_gt2 <- rowSums(gt2)
lnc_cpm$common_all <- lnc_cpm$n_samples_CPM_gt2 == length(sample_cols)
write.table(lnc_cpm, paste0(out_prefix, "_lncRNA_CPM.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
write.table(lnc_cpm[lnc_cpm$common_all, , drop = FALSE],
            paste0(out_prefix, "_common_lncRNA_CPM_gt2.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

summary_df <- data.frame(
  alpha = alpha,
  n_genes = nrow(res_out),
  n_tested_padj = sum(!is.na(res_out$padj)),
  n_padj_lt_0.05 = sum(!is.na(res_out$padj) & res_out$padj < 0.05),
  n_B_enriched_lncRNA = nrow(lncrna),
  n_lncRNA_CPM_gt2_per_sample = paste(colSums(gt2), collapse = ","),
  n_common_lncRNA_CPM_gt2 = sum(lnc_cpm$common_all),
  stringsAsFactors = FALSE
)
write.table(summary_df, paste0(out_prefix, "_summary.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
print(summary_df[, c("alpha", "n_genes", "n_tested_padj", "n_padj_lt_0.05",
                     "n_B_enriched_lncRNA", "n_common_lncRNA_CPM_gt2")], row.names = FALSE)
cat("lncRNA CPM>2 per sample (", paste(sample_cols, collapse = ","), "): ",
    paste(colSums(gt2), collapse = ","), "\n", sep = "")
writeLines(capture.output(sessionInfo()), paste0(out_prefix, "_sessionInfo.txt"))
