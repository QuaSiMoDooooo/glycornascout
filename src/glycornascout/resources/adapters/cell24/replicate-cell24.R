#!/usr/bin/env Rscript
# Purpose: Fit Cell24 exact sequences using independent biological libraries
# Created: 2026-12-03
# Creator: Quasimodo
# Last modified: 2026-12-07
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(script_path), "probability.R"))
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
counts <- as.matrix(read.delim(args[1], row.names = 1, check.names = FALSE))
meta <- read.delim(args[2], colClasses = c(sample = "character"), check.names = FALSE)
stopifnot(identical(colnames(counts), meta$sample), all(is.finite(counts)),
          all(counts >= 0), all(counts == floor(counts)), all(meta$mapped > 0),
          all(colSums(counts) <= meta$mapped))
condition <- factor(meta$condition, levels = c("input", "capture"))
design <- model.matrix(~condition)
stopifnot(!anyNA(condition), all(table(condition) > 0), nrow(design) > qr(design)$rank)
output <- data.frame(
    sequence = rownames(counts),
    model_log2fc = NA_real_,
    pvalue = 1,
    log_pvalue = 0,
    model_status = "statistical",
    stringsAsFactors = FALSE
)
descriptive <- function() {
    normalized <- sweep(counts, 2, meta$mapped, "/")
    input_mean <- rowMeans(normalized[, meta$condition == "input", drop = FALSE])
    capture_mean <- rowMeans(normalized[, meta$condition == "capture", drop = FALSE])
    log2(capture_mean + 0.5) - log2(input_mean + 0.5)
}
keep <- rowSums(counts) > 0
fit <- if (any(keep)) {
    # All mapped reads supply the exposure. The tested subset must not change it.
    tryCatch({
        y <- DGEList(counts[keep, , drop = FALSE], lib.size = meta$mapped)
        y <- estimateDisp(y, design, robust = TRUE)
        fitted <- glmQLFit(y, design, robust = TRUE, legacy = TRUE)
        test <- stable_ql(fitted, coef = 2L)
        stopifnot(identical(rownames(test), output$sequence[keep]),
                  all(is.finite(test$PValue)))
        test
    }, error = function(error) {
        message("Cell24 edgeR model unavailable; returning descriptive effects: ",
                conditionMessage(error))
        NULL
    })
} else {
    NULL
}
if (is.null(fit)) {
    output$model_log2fc <- descriptive()
    output$pvalue <- NA_real_
    output$log_pvalue <- NA_real_
    output$model_status <- "descriptive"
} else {
    output$model_log2fc[keep] <- fit$logFC
    output$pvalue[keep] <- fit$PValue
    output$log_pvalue[keep] <- fit$log_pvalue
}
write.table(output, args[3], row.names = FALSE, quote = FALSE, sep = "\t")
