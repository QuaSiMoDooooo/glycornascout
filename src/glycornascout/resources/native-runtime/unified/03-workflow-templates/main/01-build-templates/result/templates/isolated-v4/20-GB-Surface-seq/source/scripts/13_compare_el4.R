#!/usr/bin/env Rscript
# Purpose: compare the from-FASTQ EL4 reproduction with the GEO author counts,
#          the author-count DESeq2 reanalysis, and paper-reported statistics.
# Usage: 13_compare_el4.R <workdir>
# Created: 2026-10-28

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
W <- if (length(args) >= 1) args[[1]] else getwd()
outdir <- file.path(W, "results", "comparison")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
samples <- c("A1", "A2", "A3", "B1", "B2")
runs <- c(A1 = "SRR11749400", A2 = "SRR11749401", A3 = "SRR11749402",
          B1 = "SRR11749403", B2 = "SRR11749404")

read_featurecounts <- function(path) {
  first <- readLines(path, n = 1L)
  skip <- if (grepl("^# Program:featureCounts", first)) 1L else 0L
  if (grepl("\\.gz$", path)) {
    x <- fread(cmd = paste("zcat", shQuote(path)), skip = skip, sep = "\t",
               header = TRUE, quote = "", showProgress = FALSE)
  } else {
    x <- fread(path, skip = skip, sep = "\t", header = TRUE, quote = "",
               showProgress = FALSE)
  }
  data.table(gene_id = as.character(x[[1]]), count = as.numeric(x[[ncol(x)]]))
}

author_manifest <- fread(file.path(W, "metadata", "el4_author_counts.tsv"))
setnames(author_manifest, c("sample", "variation", "counts_file"))

# ---------- 1. counts vs author featureCounts ----------
count_rows <- list()
count_matrices <- list()
for (s in samples) {
  ours <- read_featurecounts(file.path(W, "results", "counts", paste0(s, ".featureCounts.txt")))
  auth <- read_featurecounts(author_manifest[sample == s, counts_file])
  setnames(ours, "count", "our_count")
  setnames(auth, "count", "author_count")
  ours_cpm <- ours$our_count / sum(ours$our_count) * 1e6
  auth_cpm <- auth$author_count / sum(auth$author_count) * 1e6
  ours[, our_cpm := ours_cpm]
  auth[, author_cpm := auth_cpm]
  m <- merge(ours, auth, by = "gene_id")
  count_matrices[[s]] <- m
  count_rows[[s]] <- data.table(
    sample = s,
    our_total_counts = sum(ours$our_count),
    author_total_counts = sum(auth$author_count),
    our_genes_detected = sum(ours$our_count > 0),
    author_genes_detected = sum(auth$author_count > 0),
    common_genes = nrow(m),
    spearman_counts = cor(m$our_count, m$author_count, method = "spearman"),
    pearson_log2cpm = cor(log2(m$our_cpm + 1), log2(m$author_cpm + 1), method = "pearson"),
    median_cpm_ratio = median((m$our_cpm + 0.01) / (m$author_cpm + 0.01))
  )
}
count_cmp <- rbindlist(count_rows)
fwrite(count_cmp, file.path(outdir, "counts_vs_author.tsv"), sep = "\t")

# ---------- 2. mapping / trimming statistics ----------
parse_star <- function(s) {
  f <- file.path(W, "results", "star", paste0(s, "_Log.final.out"))
  lines <- readLines(f)
  getv <- function(key) {
    z <- grep(key, lines, value = TRUE)
    if (!length(z)) return(NA_character_)
    trimws(sub(".*\\|", "", z[[1]]))
  }
  data.table(
    sample = s,
    input_reads = as.numeric(gsub(",", "", getv("Number of input reads"))),
    unique_reads = as.numeric(gsub(",", "", getv("Uniquely mapped reads number"))),
    unique_pct = as.numeric(sub("%", "", getv("Uniquely mapped reads %"))),
    multi_reads = as.numeric(gsub(",", "", getv("Number of reads mapped to multiple loci"))),
    multi_pct = as.numeric(sub("%", "", getv("% of reads mapped to multiple loci"))),
    unmapped_mismatch_pct = as.numeric(sub("%", "", getv("% of reads unmapped: too many mismatches"))),
    unmapped_short_pct = as.numeric(sub("%", "", getv("% of reads unmapped: too short"))),
    unmapped_other_pct = as.numeric(sub("%", "", getv("% of reads unmapped: other")))
  )
}
map_dt <- rbindlist(lapply(samples, parse_star))

parse_trim <- function(s) {
  f <- file.path(W, "results", "trimmed", paste0(runs[[s]], ".trimmomatic.log"))
  lines <- readLines(f, warn = FALSE)
  z <- grep("Input Reads", lines, value = TRUE)
  if (!length(z)) return(data.table(sample = s, raw_reads = NA_real_,
                                    surviving_reads = NA_real_, surviving_pct = NA_real_))
  nums <- as.numeric(regmatches(z[[1]], gregexpr("[0-9]+", z[[1]]))[[1]])
  data.table(sample = s, raw_reads = nums[1], surviving_reads = nums[2], surviving_pct = nums[3])
}
trim_dt <- rbindlist(lapply(samples, parse_trim))
paper_s1 <- data.table(
  sample = samples,
  paper_total_reads = c(22117239, 62069245, 15694988, 120294072, 106187703),
  paper_unique_reads = c(9734312, 29931521, 8038032, 55617225, 56243455)
)
map_dt <- merge(merge(trim_dt, map_dt, by = "sample"), paper_s1, by = "sample")
map_dt[, unique_vs_paper_pct := 100 * unique_reads / paper_unique_reads]
fwrite(map_dt, file.path(outdir, "mapping_stats.tsv"), sep = "\t")

# ---------- 3. DESeq2 comparison ----------
read_de <- function(path) {
  x <- fread(path)
  x[, gene_key := sub("\\..*$", "", gene_id)]
  x
}
our_de <- read_de(file.path(W, "results", "deseq2", "el4_raw", "EL4_raw_alpha0.1_DESeq2.tsv"))
auth_de <- read_de(file.path(W, "results", "deseq2", "el4_author", "EL4_author_alpha0.1_DESeq2.tsv"))
provided_de <- fread(file.path(W, "..", "..", "rawdata", "newdata-csRNA",
                               "20 GB Surface-seq", "GSE150237", "author-processed-data",
                               "EL4_SurfaceSeq_A_vs_B_DESeq2.tsv"))
provided_de[, gene_key := sub("\\..*$", "", gene_id)]

de_m <- merge(our_de[, .(gene_key, gene_name, gene_type, our_baseMean = baseMean,
                         our_lfc = log2FoldChange, our_padj = padj)],
              auth_de[, .(gene_key, auth_baseMean = baseMean, auth_lfc = log2FoldChange,
                          auth_padj = padj)],
              by = "gene_key")
de_ok <- de_m[is.finite(our_lfc) & is.finite(auth_lfc) & our_baseMean > 10 & auth_baseMean > 10]
de_stats <- data.table(
  metric = c("n_genes_compared", "pearson_log2FC", "spearman_log2FC",
             "spearman_neglog10_padj"),
  value = c(nrow(de_ok),
            cor(de_ok$our_lfc, de_ok$auth_lfc, method = "pearson"),
            cor(de_ok$our_lfc, de_ok$auth_lfc, method = "spearman"),
            cor(-log10(de_ok$our_padj + 1e-300), -log10(de_ok$auth_padj + 1e-300),
                method = "spearman", use = "complete.obs"))
)
fwrite(de_stats, file.path(outdir, "deseq2_vs_author_stats.tsv"), sep = "\t")

# candidate overlap
our_cand <- fread(file.path(W, "results", "deseq2", "el4_raw", "EL4_raw_alpha0.1_B_enriched_lncRNA.tsv"))
auth_cand <- fread(file.path(W, "results", "deseq2", "el4_author", "EL4_author_alpha0.1_B_enriched_lncRNA.tsv"))
prov_cand <- fread(file.path(W, "..", "..", "rawdata", "newdata-csRNA",
                             "20 GB Surface-seq", "GSE150237", "author-processed-data",
                             "EL4_SurfaceSeq_B_enriched_17_lncRNAs.tsv"))
our_names <- sort(unique(our_cand$gene_name))
auth_names <- sort(unique(auth_cand$gene_name))
prov_names <- sort(unique(prov_cand$gene_name))
cand_cmp <- data.table(
  set = c("from_FASTQ_alpha0.1", "author_counts_alpha0.1", "provided_17_list"),
  n = c(length(our_names), length(auth_names), length(prov_names)),
  genes = c(paste(our_names, collapse = ","), paste(auth_names, collapse = ","),
            paste(prov_names, collapse = ","))
)
fwrite(cand_cmp, file.path(outdir, "lncRNA_candidate_sets.tsv"), sep = "\t")
overlap <- data.table(
  comparison = c("from_FASTQ_vs_author_counts", "from_FASTQ_vs_provided_17",
                 "author_counts_vs_provided_17"),
  overlap_n = c(length(intersect(our_names, auth_names)),
                length(intersect(our_names, prov_names)),
                length(intersect(auth_names, prov_names))),
  jaccard = c(length(intersect(our_names, auth_names)) / length(union(our_names, auth_names)),
              length(intersect(our_names, prov_names)) / length(union(our_names, prov_names)),
              length(intersect(auth_names, prov_names)) / length(union(auth_names, prov_names))),
  shared = c(paste(intersect(our_names, auth_names), collapse = ","),
             paste(intersect(our_names, prov_names), collapse = ","),
             paste(intersect(auth_names, prov_names), collapse = ","))
)
fwrite(overlap, file.path(outdir, "lncRNA_candidate_overlap.tsv"), sep = "\t")

# ---------- 4. lncRNA CPM ----------
our_cpm_file <- file.path(W, "results", "deseq2", "el4_raw", "EL4_raw_alpha0.1_lncRNA_CPM.tsv")
our_lnc_cpm <- fread(our_cpm_file)
auth_lnc_cpm <- fread(file.path(W, "..", "..", "rawdata", "newdata-csRNA",
                                "20 GB Surface-seq", "GSE150237", "author-processed-data",
                                "EL4_SurfaceSeq_all_lncRNA_CPM.tsv"))
cpm_rows <- list()
for (s in samples) {
  cpm_rows[[s]] <- data.table(
    sample = s,
    from_FASTQ_lncRNA_CPM_gt2 = sum(our_lnc_cpm[[s]] > 2),
    author_lncRNA_CPM_gt2 = sum(auth_lnc_cpm[[paste0(s, "_CPM")]] > 2)
  )
}
cpm_cmp <- rbindlist(cpm_rows)
cpm_cmp <- rbind(cpm_cmp, data.table(
  sample = "common_all_5",
  from_FASTQ_lncRNA_CPM_gt2 = sum(our_lnc_cpm$common_all),
  author_lncRNA_CPM_gt2 = sum(auth_lnc_cpm$common_all_five)
))
fwrite(cpm_cmp, file.path(outdir, "lncRNA_CPM_gt2_comparison.tsv"), sep = "\t")

# common-set overlap
our_common_ids <- sub("\\..*$", "", our_lnc_cpm[common_all == TRUE, gene_id])
auth_common_ids <- sub("\\..*$", "", auth_lnc_cpm[common_all_five == TRUE, gene_id])
common_overlap <- data.table(
  from_FASTQ_common = length(our_common_ids),
  author_common = length(auth_common_ids),
  overlap = length(intersect(our_common_ids, auth_common_ids)),
  jaccard = length(intersect(our_common_ids, auth_common_ids)) /
            length(union(our_common_ids, auth_common_ids))
)
fwrite(common_overlap, file.path(outdir, "common_lncRNA_overlap.tsv"), sep = "\t")

# ---------- 5. plots ----------
plot_dt <- rbindlist(lapply(samples, function(s) {
  m <- count_matrices[[s]]
  data.table(sample = s, our = log2(m$our_cpm + 1), author = log2(m$author_cpm + 1))
}))
p1 <- ggplot(plot_dt, aes(author, our)) +
  geom_point(alpha = 0.15, size = 0.4, colour = "#1f70a9") +
  geom_abline(slope = 1, intercept = 0, colour = "red", linewidth = 0.4) +
  facet_wrap(~ sample, nrow = 1) +
  labs(x = "GEO author featureCounts log2(CPM+1)",
       y = "from-FASTQ log2(CPM+1)",
       title = "EL4 Surface-seq gene counts: reproduction vs author") +
  theme_bw(base_size = 9)
ggsave(file.path(outdir, "fig_counts_vs_author.png"), p1, width = 9, height = 2.4, dpi = 160)

p2 <- ggplot(de_ok, aes(auth_lfc, our_lfc)) +
  geom_point(alpha = 0.2, size = 0.4, colour = "#449945") +
  geom_abline(slope = 1, intercept = 0, colour = "red", linewidth = 0.4) +
  labs(x = "author-count DESeq2 log2FC (B vs A)",
       y = "from-FASTQ DESeq2 log2FC (B vs A)",
       title = sprintf("DESeq2 effect sizes (Pearson r = %.3f, n = %d)",
                       cor(de_ok$our_lfc, de_ok$auth_lfc), nrow(de_ok))) +
  theme_bw(base_size = 9)
ggsave(file.path(outdir, "fig_deseq2_vs_author.png"), p2, width = 4, height = 3.6, dpi = 160)

p3 <- ggplot(cpm_cmp[sample != "common_all_5"], aes(x = sample)) +
  geom_col(aes(y = from_FASTQ_lncRNA_CPM_gt2, fill = "from FASTQ"), width = 0.65) +
  geom_point(aes(y = author_lncRNA_CPM_gt2, colour = "GEO author counts"), size = 2.2) +
  scale_fill_manual(values = c("from FASTQ" = "#83639f"), name = NULL) +
  scale_colour_manual(values = c("GEO author counts" = "#c22f2f"), name = NULL) +
  labs(x = NULL, y = "lncRNAs with CPM > 2", title = "EL4 lncRNA detection per library") +
  theme_bw(base_size = 9)
ggsave(file.path(outdir, "fig_lncRNA_CPM.png"), p3, width = 4.6, height = 3.2, dpi = 160)

cat("=== counts vs author ===\n"); print(count_cmp)
cat("=== mapping ===\n"); print(map_dt)
cat("=== DE stats ===\n"); print(de_stats)
cat("=== candidate sets ===\n"); print(overlap)
cat("=== CPM ===\n"); print(cpm_cmp)
cat("=== common lncRNA overlap ===\n"); print(common_overlap)
