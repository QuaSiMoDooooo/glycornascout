#!/usr/bin/env Rscript
# Purpose: compare from-FASTQ PBMC Surface-FISHseq DE with author counts and paper numbers.
# Usage: 16_compare_pbmc.R <workdir> [annotation v29|v33]
# Created: 2026-10-28

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
W <- if (length(args) >= 1) args[[1]] else getwd()
annot <- if (length(args) >= 2) args[[2]] else "v29"
outdir <- file.path(W, "results", "comparison", paste0("pbmc_", annot))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

comparisons <- c("Membrane", "FACS", "Psoralen")
paper_n <- c(Membrane = 5722, FACS = 1976, Psoralen = 1571)

# ---------- mapping statistics vs Table S2 ----------
paper_s2 <- data.table(
  sample = c("PP_1_9799", "PN_C1_9799", "PN_C2_9799", "PN_1_9799",
             "FP_1_575", "FP_2_575", "FN_1_561", "FN_2_561",
             "MP_1_561", "MP_2_575", "MP_3_730",
             "MT_1_561", "MT_2_575", "MT_3_730"),
  paper_total_reads = c(5457193, 234808, 5180356, 2377320,
                        2759220, 2723909, 2797693, 2253317,
                        2811824, 2850086, 3135792,
                        5381193, 4233565, 3369136),
  paper_umr = c(4697546, 95467, 4606128, 1909222,
                2301510, 2327848, 2325819, 1865421,
                2099391, 2325989, 2443210,
                4420311, 3497718, 2663567)
)
parse_star_pbmc <- function(s) {
  f <- file.path(W, "results", "pbmc", "star", paste0(s, "_Log.final.out"))
  if (!file.exists(f)) return(NULL)
  lines <- readLines(f)
  getv <- function(key) {
    z <- grep(key, lines, value = TRUE)
    if (!length(z)) return(NA_character_)
    trimws(sub(".*\\|", "", z[[1]]))
  }
  data.table(sample = s,
             star_input_reads = as.numeric(gsub(",", "", getv("Number of input reads"))),
             star_unique_reads = as.numeric(gsub(",", "", getv("Uniquely mapped reads number"))),
             star_unique_pct = as.numeric(sub("%", "", getv("Uniquely mapped reads %"))))
}
map_list <- lapply(paper_s2$sample, parse_star_pbmc)
map_list <- Filter(Negate(is.null), map_list)
if (length(map_list)) {
  map_dt <- rbindlist(map_list, fill = TRUE)
  map_dt <- merge(paper_s2, map_dt, by = "sample", all.x = TRUE)
  trim_dt <- fread(file.path(W, "results", "qc", "pbmc_trim_stats.tsv"))
  setnames(trim_dt, c("sample", "trim_input_pairs", "trim_both_surviving", "trim_pct"))
  map_dt <- merge(map_dt, trim_dt, by = "sample", all.x = TRUE)
  # STAR reports PE input/unique counts as pairs; Table S2 reports mates ("reads").
  map_dt[, star_unique_mates := 2 * star_unique_reads]
  map_dt[, unique_vs_paper_pct := 100 * star_unique_mates / paper_umr]
  map_dt[, input_vs_paper_total_pct := 100 * trim_input_pairs / paper_total_reads]
  fwrite(map_dt, file.path(outdir, "mapping_stats.tsv"), sep = "\t")
}

read_de <- function(path) {
  x <- fread(path)
  x[, gene_key := sub("\\..*$", "", gene)]
  x
}

# ---------- DE summary grid ----------
grid_rows <- list()
de_tables <- list()
for (cmp in comparisons) {
  raw_prefix <- file.path(W, "results", "deseq2", "pbmc_raw", paste0(cmp, "_", annot))
  auth_prefix <- file.path(W, "results", "deseq2", "pbmc_author", paste0(cmp, "_author"))
  raw_grid <- fread(paste0(raw_prefix, "_filter_grid.tsv"))
  raw_grid[, annotation := annot]
  raw_grid[, paper_n := paper_n[[cmp]]]
  raw_grid[, source := "from_FASTQ"]
  grid_rows[[cmp]] <- raw_grid
  de_tables[[cmp]] <- list(
    raw = read_de(paste0(raw_prefix, "_DESeq2_all.tsv")),
    author = read_de(paste0(auth_prefix, "_DESeq2_all.tsv"))
  )
}
grid <- rbindlist(grid_rows)
fwrite(grid, file.path(outdir, "filter_grid.tsv"), sep = "\t")

# ---------- from-FASTQ vs author-count DE ----------
cmp_rows <- list()
for (cmp in comparisons) {
  r <- de_tables[[cmp]]$raw
  a <- de_tables[[cmp]]$author
  m <- merge(r[, .(gene_key, raw_lfc = log2FoldChange, raw_padj = padj,
                   raw_mean = mean_normalized_count)],
             a[, .(gene_key, auth_lfc = log2FoldChange, auth_padj = padj,
                   auth_mean = mean_normalized_count)], by = "gene_key")
  ok <- m[is.finite(raw_lfc) & is.finite(auth_lfc)]
  sig_raw <- m[!is.na(raw_padj) & raw_padj < 0.15 & raw_lfc > 1, gene_key]
  sig_auth <- m[!is.na(auth_padj) & auth_padj < 0.15 & auth_lfc > 1, gene_key]
  cmp_rows[[cmp]] <- data.table(
    comparison = cmp,
    annotation = annot,
    n_genes_compared = nrow(ok),
    pearson_log2FC = cor(ok$raw_lfc, ok$auth_lfc, method = "pearson"),
    spearman_log2FC = cor(ok$raw_lfc, ok$auth_lfc, method = "spearman"),
    from_FASTQ_up_n = length(sig_raw),
    author_count_up_n = length(sig_auth),
    overlap_up_n = length(intersect(sig_raw, sig_auth)),
    jaccard_up = length(intersect(sig_raw, sig_auth)) / length(union(sig_raw, sig_auth)),
    paper_reported_n = paper_n[[cmp]]
  )
}
cmp_dt <- rbindlist(cmp_rows)
fwrite(cmp_dt, file.path(outdir, "deseq2_vs_author.tsv"), sep = "\t")

# ---------- 118-gene intersection ----------
intersection_row <- function(de_list, rule = "up") {
  sets <- lapply(de_list, function(x) {
    if (rule == "up") x[!is.na(padj) & padj < 0.15 & log2FoldChange > 1, gene_key]
    else x[!is.na(padj) & padj < 0.15 & abs(log2FoldChange) > 1, gene_key]
  })
  Reduce(intersect, sets)
}
raw_intersection_up <- intersection_row(lapply(comparisons, function(c) de_tables[[c]]$raw))
auth_intersection_up <- intersection_row(lapply(comparisons, function(c) de_tables[[c]]$author))
raw_intersection_both <- intersection_row(lapply(comparisons, function(c) de_tables[[c]]$raw), "both")
auth_intersection_both <- intersection_row(lapply(comparisons, function(c) de_tables[[c]]$author), "both")
inter_dt <- data.table(
  set = c("from_FASTQ_up_intersection", "author_count_up_intersection",
          "from_FASTQ_both_intersection", "author_count_both_intersection"),
  n = c(length(raw_intersection_up), length(auth_intersection_up),
        length(raw_intersection_both), length(auth_intersection_both)),
  genes = c(paste(raw_intersection_up, collapse = ","),
            paste(auth_intersection_up, collapse = ","),
            paste(raw_intersection_both, collapse = ","),
            paste(auth_intersection_both, collapse = ","))
)
fwrite(inter_dt, file.path(outdir, "three_way_intersection.tsv"), sep = "\t")

# ---------- plot: reported vs reproduced ----------
plot_dt <- grid[filter == "mean_gt5" & alpha == 0.15]
p <- ggplot(plot_dt, aes(x = comparison)) +
  geom_col(aes(y = up_fc_gt2, fill = "from FASTQ (up, FC>2)"), width = 0.6) +
  geom_point(aes(y = paper_n, colour = "paper reported"), size = 3) +
  geom_text(aes(y = paper_n, label = paper_n), vjust = -0.6, size = 3, colour = "black") +
  scale_fill_manual(values = c("from FASTQ (up, FC>2)" = "#83639f"), name = NULL) +
  scale_colour_manual(values = c("paper reported" = "#c22f2f"), name = NULL) +
  labs(x = NULL, y = "significant genes (FDR < 0.15, FC > 2)",
       title = paste0("PBMC Surface-FISHseq: reproduction (", annot, ") vs paper")) +
  theme_bw(base_size = 10)
ggsave(file.path(outdir, "fig_pbmc_de_vs_paper.png"), p, width = 5.2, height = 3.6, dpi = 160)

cat("=== DE vs author ===\n"); print(cmp_dt)
cat("=== three-way intersection ===\n"); print(inter_dt[, .(set, n)])
cat("=== filter grid (mean_gt5) ===\n"); print(grid[filter == "mean_gt5"])
