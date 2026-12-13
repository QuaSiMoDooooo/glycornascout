#!/usr/bin/env Rscript
# Purpose: Reproduce paper cosine-MDS-UMAP clustering for lineage and extracellular comparisons
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
suppressPackageStartupMessages(library(umap))
suppressPackageStartupMessages(library(MASS))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop('Usage: run-clustering.R WORKSPACE author-paper-reanalysis|raw-reanalysis')
root <- normalizePath(args[1])
source <- args[2]
out <- file.path(root, 'main/03-differential-compare/result', paste0(source, '-clustering'))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fig <- file.path(root, 'main/03-differential-compare/figure')
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
id <- function(x) gsub('[^a-z0-9]+', '-', tolower(x))
hem <- c('AML2', 'AML3', 'Molm13', 'Jurkat', 'Jeko1', 'Nalm6')
nonhem <- c('HeLa', '293T', 'A549', 'Huh7', 'DiFi', 'LPS853', 'LN308')
comparisons <- list(lineage = c(hem, nonhem), extracellular = c('HeLa', '293T', 'A549', 'Huh7', 'DiFi', 'DiFi sEV', 'DiFi Exomere', 'DiFi Supermere'))
statistics <- list()
cosine_distance <- function(x) {
  valid <- is.finite(x)
  x[!valid] <- 0
  inner <- tcrossprod(x)
  norm_pair <- tcrossprod(x^2, valid * 1)
  denominator <- sqrt(norm_pair * t(norm_pair))
  distance <- 1 - inner / denominator
  distance[!is.finite(distance)] <- 1
  distance[distance < 0] <- 0
  distance[distance > 2] <- 2
  diag(distance) <- 0
  distance
}
adjusted_rand <- function(left, right) {
  pairs <- function(x) x * (x - 1) / 2
  tab <- table(left, right)
  observed <- sum(pairs(tab))
  expected <- sum(pairs(rowSums(tab))) * sum(pairs(colSums(tab))) / pairs(sum(tab))
  (observed - expected) / ((sum(pairs(rowSums(tab))) + sum(pairs(colSums(tab)))) / 2 - expected)
}
for (comparison in names(comparisons)) {
  groups <- comparisons[[comparison]]
  frames <- setNames(lapply(groups, function(g) read.csv(file.path(root, 'main/03-differential-compare/result', source, id(g), 'wald-all.csv'), stringsAsFactors = FALSE)), groups)
  for (metric in c('weighted-z', 'expression')) {
    vectors <- lapply(frames, function(d) {
      expression <- log1p((d$baseMean_pI + d$baseMean_cI) / 2)
      value <- if (metric == 'weighted-z') d$z_delta * expression else expression
      setNames(value, d$transcript_id)
    })
    tx <- sort(Reduce(union, lapply(vectors, names)))
    M <- do.call(rbind, lapply(vectors, function(v) v[tx]))
    rownames(M) <- groups
    keep <- colSums(is.finite(M)) >= 4
    M <- M[, keep, drop = FALSE]
    means <- colMeans(M, na.rm = TRUE)
    sds <- apply(M, 2, sd, na.rm = TRUE)
    sds[!is.finite(sds) | sds == 0] <- 1
    M <- sweep(sweep(M, 2, means, '-'), 2, sds, '/')
    distance <- matrix(0, nrow(M), nrow(M), dimnames = list(groups, groups))
    for (i in seq_len(nrow(M))) for (j in seq_len(nrow(M))) {
      ok <- is.finite(M[i, ]) & is.finite(M[j, ])
      a <- M[i, ok]
      b <- M[j, ok]
      denom <- sqrt(sum(a^2)) * sqrt(sum(b^2))
      distance[i, j] <- if (denom > 0) 1 - sum(a * b) / denom else 1
    }
    diag(distance) <- 0
    mds <- cmdscale(as.dist(distance), k = min(9, length(groups) - 1))
    config <- umap.defaults
    config$min_dist <- .22
    config$n_neighbors <- min(10, length(groups) - 1)
    config$random_state <- 42
    set.seed(42)
    layout <- umap(mds, config = config)$layout
    set.seed(42)
    cluster <- kmeans(layout, centers = 2, nstart = 25)$cluster
    category <- if (comparison == 'lineage') ifelse(groups %in% hem, 'hematopoietic', 'non-hematopoietic') else ifelse(grepl('DiFi ', groups, fixed = TRUE), 'EV-NVEP', 'cellular')
    frame <- data.frame(group = groups, UMAP1 = layout[, 1], UMAP2 = layout[, 2], category = factor(category), cluster)
    frame$origin <- if (comparison == 'lineage') ifelse(groups %in% hem, 'hematopoietic', ifelse(groups %in% c('LPS853', 'LN308'), 'mesenchymal-neural', 'epithelial')) else category
    manova_result <- summary(manova(cbind(UMAP1, UMAP2) ~ category, data = frame), test = 'Wilks')$stats
    lda_result <- MASS::lda(category ~ UMAP1 + UMAP2, data = frame)
    frame$LD1 <- predict(lda_result)$x[, 1]
    t <- t.test(LD1 ~ category, data = frame)
    pred <- predict(lda_result)$class
    statistics[[paste(comparison, metric)]] <- data.frame(comparison, metric, groups = nrow(frame), transcripts = ncol(M), min_presence = 4, min_dist = .22, n_neighbors = config$n_neighbors, seed = 42, MDS_dimensions = ncol(mds), manova_Wilks_p = manova_result[1, 'Pr(>F)'], Welch_LD1_p = t$p.value, LDA_resubstitution_accuracy = mean(pred == frame$category), kmeans_adjusted_Rand = adjusted_rand(cluster, category))
    write.csv(frame, file.path(out, paste0(comparison, '.', metric, '.coordinates.csv')), row.names = FALSE)
    write.csv(distance, file.path(out, paste0(comparison, '.', metric, '.cosine-distance.csv')))
    write.csv(M, file.path(out, paste0(comparison, '.', metric, '.scaled-matrix.csv')))
    pdf(file.path(fig, paste0(source, '.', comparison, '.', metric, '.heatmap.pdf')), width = 11, height = 7)
    heatmap(M, Rowv = as.dendrogram(hclust(as.dist(distance))), Colv = as.dendrogram(hclust(as.dist(cosine_distance(t(M))))), scale = 'none', labCol = NA, margins = c(3, 10), col = colorRampPalette(c('#1f70a9', 'white', '#c22f2f'))(101), main = paste(comparison, metric))
    dev.off()
    pdf(file.path(fig, paste0(source, '.', comparison, '.', metric, '.pdf')), width = 7, height = 6)
    colors <- setNames(c('#83639f', '#ea7827', '#449945')[seq_along(unique(frame$origin))], unique(frame$origin))
    plot(frame$UMAP1, frame$UMAP2, col = colors[frame$origin], pch = 19, xlab = 'UMAP1', ylab = 'UMAP2', main = paste(comparison, metric))
    for (cl in sort(unique(cluster))) {
      points <- frame[cluster == cl, c('UMAP1', 'UMAP2')]
      if (nrow(points) >= 3) {
        hull <- chull(points$UMAP1, points$UMAP2)
        polygon(points[hull, ], col = adjustcolor('#999999', alpha.f = .12), border = '#999999')
      }
    }
    points(frame$UMAP1, frame$UMAP2, col = colors[frame$origin], pch = 19)
    text(frame$UMAP1, frame$UMAP2, labels = frame$group, pos = 3, cex = .7)
    legend('bottomright', legend = names(colors), col = colors, pch = 19, bty = 'n')
    dev.off()
  }
}
write.csv(do.call(rbind, statistics), file.path(out, 'statistics.csv'), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, 'session-info.txt'))
