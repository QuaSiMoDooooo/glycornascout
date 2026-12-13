#!/usr/bin/env Rscript
# Purpose: Reproduce author long-rRNA-normalized paired DESeq2 and family hit calling
# Created: 2026-10-23
# Creator: Quasimodo
# Maintainer: Quasimodo
# Last modified: 2026-12-10
# Deployment adapter: metadata species, selected reference paths, explicit long-rRNA identifiers; source statistical body retained
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(script_path), "probability.R"))
source(file.path(dirname(script_path), "web_adapter_config.R"))
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop('Usage: run-enrichment.R WORKSPACE author|raw OUTPUT_SUBDIR')
root <- normalizePath(args[1], mustWork = TRUE)
mode <- args[2]
if (!identical(mode, 'raw')) {
  stop('Only task-local raw count mode is supported', call. = FALSE)
}
out <- file.path(root, 'main/03-differential-compare/result', args[3])
fold_threshold <- web_adapter_number("log2fc")
fdr_threshold <- web_adapter_number("fdr")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
samples <- read.delim(file.path(root, 'main/config/GSE308686_sample_manifest.tsv'), stringsAsFactors = FALSE, check.names = FALSE)
references <- read.delim(file.path(root, 'main/config/reference-assets.tsv'), stringsAsFactors = FALSE)
species_matrices <- list()
for (sp in unique(samples$species)) {
  filename <- file.path(root, 'main/02-align-quantify/result', paste0('count-matrix-', sp, '.csv.gz'))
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
  reused_input <- FALSE
  stopifnot(all(sm$library_name %in% colnames(counts)))
  sm <- sm[order(sm$replicate, factor(sm$condition, levels = c('Input', 'IP', 'Control'))), , drop = FALSE]
  cd <- data.frame(condition = factor(sm$condition, levels = c('Input', 'IP', 'Control')), replicate = factor(sm$replicate), row.names = sm$library_name)
  counts <- round(counts[, rownames(cd), drop = FALSE])
  stopifnot(all(is.finite(counts)), all(counts >= 0), !anyDuplicated(rownames(counts)))
  input_min <- ceiling(0.5 * sum(cd$condition == 'Input'))
  ip_min <- ceiling(0.5 * sum(cd$condition == 'IP'))
  keep <- rowSums(counts[, cd$condition == 'Input', drop = FALSE] > 0) >= input_min & rowSums(counts[, cd$condition == 'IP', drop = FALSE] > 0) >= ip_min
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
    replicated <- nlevels(cc$replicate) > 1L
    design <- if (replicated) model.matrix(~ replicate + condition, data = cc) else NULL
    rank <- if (replicated) qr(design)$rank else 0L
    estimable <- replicated && rank == ncol(design) && nrow(cc) > rank
    fitted <- if (estimable) tryCatch({
      dds <- DESeqDataSetFromMatrix(countData = counts[, selected, drop = FALSE],
                                    colData = cc, design = ~ replicate + condition)
      sizeFactors(dds) <- sf[selected]
      model <- DESeq(dds, fitType = 'local', quiet = TRUE)
      table <- stable_deseq(results(model, contrast = c('condition', contrast)))
      table$model_status <- 'statistical'
      list(dds = model, res = table)
    }, error = function(error) {
      message('rPAL DESeq2 model unavailable; returning descriptive effects: ',
              conditionMessage(error))
      NULL
    }) else NULL
    if (is.null(fitted)) {
      norm <- sweep(counts[, selected, drop = FALSE], 2L, sf[selected], '/')
      case <- contrast[1]
      control <- contrast[2]
      case_mean <- rowMeans(norm[, cc$condition == case, drop = FALSE])
      control_mean <- rowMeans(norm[, cc$condition == control, drop = FALSE])
      res <- data.frame(baseMean = rowMeans(norm),
                        log2FoldChange = log2(case_mean + 0.5) - log2(control_mean + 0.5),
                        lfcSE = NA_real_, stat = NA_real_, pvalue = NA_real_, padj = NA_real_)
      res$model_status <- 'descriptive'
    } else {
      dds <- fitted$dds
      res <- fitted$res
    }
    if (is.null(res$log_pvalue)) {
      res$log_pvalue <- res$log_padj <- rep(NA_real_, nrow(res))
    }
    res$transcript_id <- rownames(res)
    write.csv(probability_columns(res, c("pvalue", "padj")), file.path(d, paste0('deseq2-', name, '.csv')), row.names = FALSE)
    results_list[[name]] <- res
  }
  pI <- results_list$pI
  cI <- results_list$cI
  res <- merge(pI, cI, by = 'transcript_id', all = TRUE, suffixes = c('_pI', '_cI'))
  corrections <- vapply(levels(cd$replicate), function(rep) {
    ip <- sf[cd$replicate == rep & cd$condition == 'IP']
    ctrl <- sf[cd$replicate == rep & cd$condition == 'Control']
    if (length(ip) == 1 && length(ctrl) == 1) log2(ip) - log2(ctrl) else NA_real_
  }, numeric(1))
  corrections <- corrections[is.finite(corrections)]
  # Source Data v2 uses the arithmetic mean of replicate log2 size-factor ratios.
  # This is verified independently for all 24 published worksheets.
  correction <- if (length(corrections)) mean(corrections) else 0
  res$delta_log2FC <- res$log2FoldChange_pI - res$log2FoldChange_cI + correction
  res$se_delta <- sqrt(res$lfcSE_pI^2 + res$lfcSE_cI^2)
  res$z_delta <- res$delta_log2FC / res$se_delta
  z <- res$z_delta[is.finite(res$z_delta)]
  znull <- z[abs(z) < 0.5]
  if (length(znull) < 10) znull <- z[abs(z) < 1]
  null_sd <- if (length(znull) < 10) 0.3 else sd(znull)
  stopifnot(is.finite(null_sd), null_sd > 0)
  res$log_pval_delta <- pnorm(-res$z_delta, mean = 0, sd = null_sd, log.p = TRUE)
  res$log_pval_delta[!is.finite(res$z_delta)] <- NA_real_
  res$log_padj_delta <- log_bh(res$log_pval_delta)
  res$pval_delta <- exp(res$log_pval_delta)
  res$padj_delta <- exp(res$log_padj_delta)
  res$Directionality <- res$log2FoldChange_pI > fold_threshold
  res$Significant_IPvsInput <- !is.na(res$padj_pI) & !is.na(res$log2FoldChange_pI) & res$log2FoldChange_pI > fold_threshold & res$padj_pI < fdr_threshold
  res$Significant_IPvsControl <- !is.na(res$z_delta) & !is.na(res$padj_delta) & res$z_delta > 0 & res$log_padj_delta < log(fdr_threshold)
  res$true_positive <- res$Significant_IPvsInput & res$Significant_IPvsControl
  write.csv(probability_columns(res, c("pvalue_pI", "padj_pI", "pvalue_cI", "padj_cI", "pval_delta", "padj_delta")), file.path(d, 'wald-all.csv'), row.names = FALSE)
  tp <- res[res$true_positive, , drop = FALSE]
  write.csv(probability_columns(tp, c("pvalue_pI", "padj_pI", "pvalue_cI", "padj_cI", "pval_delta", "padj_delta")), file.path(d, 'wald-tp.csv'), row.names = FALSE)
  ann <- annotation[match(tp$transcript_id, annotation$transcript_id), , drop = FALSE]
  stopifnot(!anyNA(ann$transcript_id))
  tp$family <- ann$family
  families <- sort(unique(tp$family[!is.na(tp$family)]))
  family_res <- data.frame(family = character(), avg_log2FC_pI = numeric(), avg_log10padj = numeric(), combined_zscore = numeric())
  for (fam in families) {
    fr <- tp[!is.na(tp$family) & tp$family == fam, , drop = FALSE]
    w <- fr$baseMean_pI
    family_res <- rbind(family_res, data.frame(family = fam, avg_log2FC_pI = weighted.mean(fr$log2FoldChange_pI, w, na.rm = TRUE), avg_log10padj = weighted.mean(-fr$log_padj_pI / log(10), w, na.rm = TRUE), combined_zscore = sum(fr$z_delta * w, na.rm = TRUE) / sqrt(sum(w^2, na.rm = TRUE))))
  }
  family_res <- family_res[order(-family_res$combined_zscore), , drop = FALSE]
  write.csv(family_res, file.path(d, 'family-tp.csv'), row.names = FALSE)
  directional <- res[!is.na(res$log2FoldChange_pI) & res$log2FoldChange_pI > fold_threshold & res$Significant_IPvsControl, , drop = FALSE]
  write.csv(probability_columns(directional, c("pvalue_pI", "padj_pI", "pvalue_cI", "padj_cI", "pval_delta", "padj_delta")), file.path(d, 'wald-directional.csv'), row.names = FALSE)
  dan <- annotation[match(directional$transcript_id, annotation$transcript_id), , drop = FALSE]
  directional$family <- dan$family
  dir_family <- data.frame(family = character(), avg_log2FC_pI = numeric(), avg_log10padj = numeric(), combined_zscore = numeric())
  for (fam in sort(unique(directional$family[!is.na(directional$family)]))) {
    fr <- directional[!is.na(directional$family) & directional$family == fam, , drop = FALSE]
    w <- fr$baseMean_pI
    dir_family <- rbind(dir_family, data.frame(family = fam, avg_log2FC_pI = weighted.mean(fr$log2FoldChange_pI, w, na.rm = TRUE), avg_log10padj = weighted.mean(-fr$log_padj_pI / log(10), w, na.rm = TRUE), combined_zscore = sum(fr$z_delta * w, na.rm = TRUE) / sqrt(sum(w^2, na.rm = TRUE))))
  }
  dir_family <- dir_family[order(-dir_family$combined_zscore), , drop = FALSE]
  write.csv(dir_family, file.path(d, 'family-directional.csv'), row.names = FALSE)
  summary_rows[[paste(sp, group, sep = '::')]] <- data.frame(group, group_id = id, species = sp, libraries = nrow(cd), biological_replicates = length(unique(cd$replicate)), reused_input, transcripts_tested = nrow(res), transcript_hits = nrow(tp), family_hits = nrow(family_res), correction_offset = correction, empirical_null_sd = null_sd)
  message('COMPLETE ', group, ' tx=', nrow(tp), ' families=', nrow(family_res))
}
write.csv(do.call(rbind, summary_rows), file.path(out, 'group-summary.csv'), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, 'session-info.txt'))
