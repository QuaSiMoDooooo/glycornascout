#!/usr/bin/env Rscript
# Purpose: Reproduce author long-rRNA-normalized paired DESeq2 and family hit calling
# Created: 2026-10-23
# Creator: Quasimodo
# Maintainer: Quasimodo
# Last modified: 2026-10-30
# Deployment adapter: metadata species, selected reference paths, explicit long-rRNA identifiers; source statistical body retained
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop('Usage: run-enrichment.R WORKSPACE author|raw OUTPUT_SUBDIR')
root <- normalizePath(args[1], mustWork = TRUE)
mode <- args[2]
out <- file.path(root, 'main/03-differential-compare/result', args[3])
dir.create(out, recursive = TRUE, showWarnings = FALSE)
raw_root <- '/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/25 biorixv rPAL-seq'
upstream <- file.path(raw_root, 'rPAL-seq-source')
samples <- read.delim(file.path(root, 'main/config/GSE308686_sample_manifest.tsv'), stringsAsFactors = FALSE, check.names = FALSE)
references <- read.delim(file.path(root, 'main/config/reference-assets.tsv'), stringsAsFactors = FALSE)
species_matrices <- list()
for (sp in unique(samples$species)) {
  filename <- if (mode == 'author') file.path(raw_root, 'GSE308686/processed', paste0('GSE308686_count_matrix_', sp, '.csv.gz')) else file.path(root, 'main/02-align-quantify/result', paste0('count-matrix-', sp, '.csv.gz'))
  species_matrices[[sp]] <- as.matrix(read.csv(filename, row.names = 1, check.names = FALSE))
}
# The current author annotation calls precursor entries 'pre-ribosomal RNA'.
# Include equivalent 45S/28S/18S labels to implement the paper's long-rRNA definition.
rrna_families <- c('45S ribosomal RNA', '45S pre-ribosomal RNA', '28S ribosomal RNA', '28S pre-ribosomal RNA', '18S ribosomal RNA', '18S pre-ribosomal RNA', 'l-rRNA', 's-rRNA')
summary_rows <- list()
groups <- unique(samples[, c('species', 'experiment_group'), drop = FALSE])
selected <- Sys.getenv('RPAL_GROUPS', '')
if (nzchar(selected)) groups <- groups[groups$experiment_group %in% strsplit(selected, ';', fixed = TRUE)[[1]], , drop = FALSE]
for (group_index in seq_len(nrow(groups))) {
  group <- groups$experiment_group[group_index]
  group_species <- groups$species[group_index]
  message('GROUP ', group, ' source=', mode)
  sm <- samples[samples$species == group_species & samples$experiment_group == group, , drop = FALSE]
  sp <- unique(sm$species)
  stopifnot(length(sp) == 1)
  counts <- species_matrices[[sp]]
  annotation <- read.csv(references$transcript_family[match(sp, references$species)], stringsAsFactors = FALSE)
  # GSE308686 contains no separate low-input Input libraries. Reuse the matched
  # standard-input biological sample, explicitly preserving the real library ID.
  reused_input <- grepl('low-input', group, fixed = TRUE)
  if (reused_input) {
    input_group <- sub(', low-input', '', group, fixed = TRUE)
    input <- samples[samples$species == sp & samples$experiment_group == input_group & samples$condition == 'Input', , drop = FALSE]
    stopifnot(setequal(input$replicate, sm$replicate))
    sm <- rbind(input, sm)
  }
  stopifnot(all(sm$library_name %in% colnames(counts)))
  sm <- sm[order(sm$replicate, factor(sm$condition, levels = c('Input', 'IP', 'Control'))), , drop = FALSE]
  cd <- data.frame(condition = factor(sm$condition, levels = c('Input', 'IP', 'Control')), replicate = factor(sm$replicate), row.names = sm$library_name)
  counts <- round(counts[, rownames(cd), drop = FALSE])
  stopifnot(all(is.finite(counts)), all(counts >= 0), !anyDuplicated(rownames(counts)))
  keep <- rowSums(counts[, cd$condition == 'Input', drop = FALSE] > 0) >= 2 & rowSums(counts[, cd$condition == 'IP', drop = FALSE] > 0) >= 2
  counts <- counts[keep, , drop = FALSE]
  rrna_ids <- read.delim(references$long_rrna_ids[match(sp, references$species)], stringsAsFactors = FALSE)$transcript_id
  rrna_total <- colSums(counts[rownames(counts) %in% rrna_ids, , drop = FALSE])
  sf <- rrna_total / mean(rrna_total)
  stopifnot(all(is.finite(sf)), all(sf > 0))
  counts <- counts[!rownames(counts) %in% rrna_ids, , drop = FALSE]
  id <- paste(sp, gsub('[^a-z0-9]+', '-', tolower(group)), sep = '-')
  d <- file.path(out, id)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  write.csv(data.frame(library = rownames(cd), cd, long_rrna_umi = rrna_total, size_factor = sf, reused_input), file.path(d, 'normalization.csv'), row.names = FALSE)
  comparisons <- list(pI = c('IP', 'Input'), cI = c('Control', 'Input'))
  results_list <- list()
  for (name in names(comparisons)) {
    contrast <- comparisons[[name]]
    selected <- cd$condition %in% contrast
    cc <- droplevels(cd[selected, , drop = FALSE])
    dds <- DESeqDataSetFromMatrix(countData = counts[, selected, drop = FALSE], colData = cc, design = ~ replicate + condition)
    sizeFactors(dds) <- sf[selected]
    dds <- DESeq(dds, fitType = 'local', quiet = TRUE)
    res <- as.data.frame(results(dds, contrast = c('condition', contrast)))
    res$transcript_id <- rownames(res)
    write.csv(res, file.path(d, paste0('deseq2-', name, '.csv')), row.names = FALSE)
    results_list[[name]] <- res
  }
  pI <- results_list$pI
  cI <- results_list$cI
  res <- merge(pI, cI, by = 'transcript_id', all = TRUE, suffixes = c('_pI', '_cI'))
  corrections <- vapply(levels(cd$replicate), function(rep) {
    ip <- sf[cd$replicate == rep & cd$condition == 'IP']
    ctrl <- sf[cd$replicate == rep & cd$condition == 'Control']
    stopifnot(length(ip) == 1, length(ctrl) == 1)
    -log2(ctrl / ip)
  }, numeric(1))
  # Source Data v2 uses the arithmetic mean of replicate log2 size-factor ratios.
  # This is verified independently for all 24 published worksheets.
  correction <- mean(corrections)
  res$delta_log2FC <- res$log2FoldChange_pI - res$log2FoldChange_cI + correction
  res$se_delta <- sqrt(res$lfcSE_pI^2 + res$lfcSE_cI^2)
  res$z_delta <- res$delta_log2FC / res$se_delta
  z <- res$z_delta[is.finite(res$z_delta)]
  znull <- z[abs(z) < 0.5]
  if (length(znull) < 10) znull <- z[abs(z) < 1]
  null_sd <- if (length(znull) < 10) 0.3 else sd(znull)
  stopifnot(is.finite(null_sd), null_sd > 0)
  res$pval_delta <- pnorm(-res$z_delta, mean = 0, sd = null_sd)
  res$padj_delta <- p.adjust(res$pval_delta, method = 'BH')
  res$Directionality <- res$log2FoldChange_pI > 0.5
  res$Significant_IPvsInput <- !is.na(res$padj_pI) & !is.na(res$log2FoldChange_pI) & res$log2FoldChange_pI > 0.5 & res$padj_pI < 0.05
  res$Significant_IPvsControl <- !is.na(res$z_delta) & !is.na(res$padj_delta) & res$z_delta > 0 & res$padj_delta < 0.05
  res$true_positive <- res$Significant_IPvsInput & res$Significant_IPvsControl
  write.csv(res, file.path(d, 'wald-all.csv'), row.names = FALSE)
  tp <- res[res$true_positive, , drop = FALSE]
  write.csv(tp, file.path(d, 'wald-tp.csv'), row.names = FALSE)
  ann <- annotation[match(tp$transcript_id, annotation$transcript_id), , drop = FALSE]
  stopifnot(!anyNA(ann$transcript_id))
  tp$family <- ann$family
  families <- sort(unique(tp$family[!is.na(tp$family)]))
  family_res <- data.frame(family = character(), avg_log2FC_pI = numeric(), avg_log10padj = numeric(), combined_zscore = numeric())
  for (fam in families) {
    fr <- tp[!is.na(tp$family) & tp$family == fam, , drop = FALSE]
    w <- fr$baseMean_pI
    family_res <- rbind(family_res, data.frame(family = fam, avg_log2FC_pI = weighted.mean(fr$log2FoldChange_pI, w, na.rm = TRUE), avg_log10padj = weighted.mean(-log10(fr$padj_pI), w, na.rm = TRUE), combined_zscore = sum(fr$z_delta * w, na.rm = TRUE) / sqrt(sum(w^2, na.rm = TRUE))))
  }
  family_res <- family_res[order(-family_res$combined_zscore), , drop = FALSE]
  write.csv(family_res, file.path(d, 'family-tp.csv'), row.names = FALSE)
  directional <- res[!is.na(res$log2FoldChange_pI) & res$log2FoldChange_pI > 0.5 & res$Significant_IPvsControl, , drop = FALSE]
  write.csv(directional, file.path(d, 'wald-directional.csv'), row.names = FALSE)
  dan <- annotation[match(directional$transcript_id, annotation$transcript_id), , drop = FALSE]
  directional$family <- dan$family
  dir_family <- data.frame(family = character(), avg_log2FC_pI = numeric(), avg_log10padj = numeric(), combined_zscore = numeric())
  for (fam in sort(unique(directional$family[!is.na(directional$family)]))) {
    fr <- directional[!is.na(directional$family) & directional$family == fam, , drop = FALSE]
    w <- fr$baseMean_pI
    dir_family <- rbind(dir_family, data.frame(family = fam, avg_log2FC_pI = weighted.mean(fr$log2FoldChange_pI, w, na.rm = TRUE), avg_log10padj = weighted.mean(-log10(fr$padj_pI), w, na.rm = TRUE), combined_zscore = sum(fr$z_delta * w, na.rm = TRUE) / sqrt(sum(w^2, na.rm = TRUE))))
  }
  dir_family <- dir_family[order(-dir_family$combined_zscore), , drop = FALSE]
  write.csv(dir_family, file.path(d, 'family-directional.csv'), row.names = FALSE)
  summary_rows[[paste(sp, group, sep = '::')]] <- data.frame(group, group_id = id, species = sp, libraries = nrow(cd), biological_replicates = length(unique(cd$replicate)), reused_input, transcripts_tested = nrow(res), transcript_hits = nrow(tp), family_hits = nrow(family_res), correction_offset = correction, empirical_null_sd = null_sd)
  message('COMPLETE ', group, ' tx=', nrow(tp), ' families=', nrow(family_res))
}
write.csv(do.call(rbind, summary_rows), file.path(out, 'group-summary.csv'), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, 'session-info.txt'))
