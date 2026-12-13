#!/usr/bin/env Rscript
# Purpose: Apply source VEGF DESeq2 contrasts with metadata-selected matched Inputs
# Created: Unknown
# Creator: Unknown
# Maintainer: Quasimodo
# Last modified: 2026-10-30
# Deployment adapter: three original Input sample IDs from metadata; source statistical arithmetic unchanged
# DESeq2 reproduction of Chai et al., Nature 2026 (GSE279647).
#
# Two models are fitted, as described in the paper:
#   pI : VEGFA165 IP versus input
#   cI : noVEGFA165 control IP versus input
# Size factors are estimated from all transcripts except the long rRNAs
# (18S, 28S, 45S). A centred Z-score compares the two log2 fold changes:
#
#   z_centered = (log2FC_pI - log2FC_cI + dSF) /
#                sqrt(lfcSE_pI^2 + lfcSE_cI^2)
#   dSF = log2(size factor_cI / size factor_pI)
#
# The empirical null is the SD of |z_centered| < 0.5 (Gaussian), and the
# one-sided p-value for enrichment (z > 0) is 2 * pnorm(-z / sd_null);
# z <= 0 receives p = 1. P values are BH-adjusted.
#
# Usage:
#   Rscript fit-deseq2.R counts.tsv samples.tsv transcripts.tsv outdir

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
    stop("usage: fit-deseq2.R counts.tsv samples.tsv transcripts.tsv outdir")
}
counts_file <- args[1]
samples_file <- args[2]
transcripts_file <- args[3]
outdir <- args[4]
norm_method <- "deseq"
dsf_override <- NA_real_
i <- 5
while (i <= length(args)) {
    if (args[i] == "--normalization") {
        norm_method <- args[i + 1]; i <- i + 2
    } else if (args[i] == "--dsf") {
        dsf_override <- as.numeric(args[i + 1]); i <- i + 2
    } else {
        stop("unknown argument: ", args[i])
    }
}
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

counts <- read.delim(counts_file, row.names = 1, check.names = FALSE)
samples <- read.delim(samples_file, stringsAsFactors = FALSE)
tx <- read.delim(transcripts_file, stringsAsFactors = FALSE)

stopifnot(all(samples$sample_id %in% colnames(counts)))
counts <- as.matrix(counts[, samples$sample_id, drop = FALSE])
n_before <- nrow(counts)
counts <- counts[rowSums(counts) > 0, , drop = FALSE]
cat("transcripts with any count:", nrow(counts), "of", n_before, "\n")

# Long rRNAs excluded from size-factor estimation (paper: 18S, 28S, 45S).
long_rrna <- grepl("18S|28S|45S", tx$product, ignore.case = TRUE)
names(long_rrna) <- tx$transcript_id
control_genes <- !long_rrna[rownames(counts)]
control_genes[is.na(control_genes)] <- TRUE
cat("size-factor control genes:", sum(control_genes), "of", nrow(counts), "\n")
total_target <- mean(colSums(counts))
cat("normalization:", norm_method, " total-count target:", total_target, "\n")

fit_model <- function(cond_a, cond_b) {
    keep <- samples$condition %in% c(cond_a, cond_b)
    s <- samples[keep, , drop = FALSE]
    m <- counts[, s$sample_id, drop = FALSE]
    s$condition <- factor(s$condition, levels = c(cond_a, cond_b))
    dds <- DESeqDataSetFromMatrix(m, s, design = ~condition)
    if (norm_method == "total") {
        sizeFactors(dds) <- colSums(m) / total_target
    } else {
        dds <- estimateSizeFactors(dds, controlGenes = control_genes)
    }
    dds <- DESeq(dds, quiet = TRUE)
    res <- results(dds, contrast = c("condition", cond_b, cond_a))
    list(dds = dds, res = res, samples = s)
}

pI <- fit_model("input", "vegf")
cI <- fit_model("input", "control")

sf_pI <- sizeFactors(pI$dds)
sf_cI <- sizeFactors(cI$dds)
sf_tab <- data.frame(
    sample_id = c(names(sf_pI), names(sf_cI)),
    model = c(rep("pI", length(sf_pI)), rep("cI", length(sf_cI))),
    size_factor = c(sf_pI, sf_cI)
)
write.table(sf_tab, file.path(outdir, "size-factors.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write_results <- function(res, prefix) {
    out <- data.frame(
        transcript_id = rownames(res),
        baseMean = res$baseMean,
        log2FoldChange = res$log2FoldChange,
        lfcSE = res$lfcSE,
        stat = res$stat,
        pvalue = res$pvalue,
        padj = res$padj,
        stringsAsFactors = FALSE
    )
    names(out)[-1] <- paste0(names(out)[-1], "_", prefix)
    out
}
res_pI <- write_results(pI$res, "pI")
res_cI <- write_results(cI$res, "cI")

# dSF: average size-factor correction across the three replicate-matched
# input samples (shared by both models). The constant scale difference between
# the two separate DESeq2 fits is what this term corrects.
input_meta <- samples[samples$condition == "input", , drop = FALSE]
stopifnot(nrow(input_meta) >= 2L, !anyDuplicated(input_meta$replicate))
input_meta <- input_meta[order(as.character(input_meta$replicate)), , drop = FALSE]
input_samples <- input_meta$sample_id
stopifnot(all(input_samples %in% names(sf_cI)), all(input_samples %in% names(sf_pI)))
dsf_input <- mean(log2(sf_cI[input_samples] / sf_pI[input_samples]))
dsf_mean <- log2(mean(sf_cI) / mean(sf_pI))
cat("dSF (input-matched mean):", dsf_input, "\n")
cat("dSF (mean size factors):", dsf_mean, "\n")

combined <- merge(res_pI, res_cI, by = "transcript_id", all = TRUE, sort = FALSE)
dsf_used <- if (is.na(dsf_override)) dsf_input else dsf_override
cat("dSF used for centred Z:", dsf_used, "\n")
combined$delta_log2FC <- combined$log2FoldChange_pI - combined$log2FoldChange_cI + dsf_used
combined$se_delta <- sqrt(combined$lfcSE_pI^2 + combined$lfcSE_cI^2)
combined$z_centered <- combined$delta_log2FC / combined$se_delta

central <- combined$z_centered[!is.na(combined$z_centered) & abs(combined$z_centered) < 0.5]
sd_null <- sd(central)
cat("empirical null: n =", length(central), " sd =", sd_null, "\n")
combined$pval_centered <- ifelse(
    is.na(combined$z_centered), NA,
    ifelse(combined$z_centered > 0,
           2 * pnorm(-combined$z_centered / sd_null), 1)
)
combined$padj_centered <- p.adjust(combined$pval_centered, method = "BH")

combined$DESeqFilter <- !is.na(combined$padj_pI) & combined$padj_pI < 0.05 &
    !is.na(combined$log2FoldChange_pI) & combined$log2FoldChange_pI > 0.5
combined$TP <- combined$DESeqFilter &
    !is.na(combined$padj_centered) & combined$padj_centered < 0.05 &
    !is.na(combined$z_centered) & combined$z_centered > 0

write.table(res_pI, file.path(outdir, "deseq2-pI.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(res_cI, file.path(outdir, "deseq2-cI.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(combined, file.path(outdir, "deseq2-combined.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

info <- c(
    paste("DESeq2", as.character(packageVersion("DESeq2"))),
    paste("R", R.version.string),
    paste("size-factor control genes", sum(control_genes)),
    paste("normalization", norm_method),
    paste("total_count_target", total_target),
    paste("dSF_input_matched", dsf_input),
    paste("dSF_used", dsf_used),
    paste("dSF_mean_size_factors", dsf_mean),
    paste("null_n", length(central)),
    paste("null_sd", sd_null),
    paste("TP", sum(combined$TP, na.rm = TRUE)),
    paste("DESeqFilter", sum(combined$DESeqFilter, na.rm = TRUE))
)
writeLines(info, file.path(outdir, "model-info.txt"))
cat("wrote", outdir, "\n")
