# Purpose: Preserve log probabilities for the Web workflows' native tests
# Created: 2026-12-07
# Creator: Quasimodo
# Last modified: 2026-12-07

finite_model_effects <- function(table) {
  # A failed coefficient estimate has no quantitative effect to report.
  columns <- grep("^(logFC|logOR|log2FoldChange|delta_log2FC)($|_)", names(table), value = TRUE)
  for (column in columns) table[[column]][!is.finite(table[[column]])] <- NA_real_
  table
}

log_bh <- function(log_p) {
  result <- rep(NA_real_, length(log_p))
  keep <- which(!is.na(log_p))
  order <- keep[order(log_p[keep])]
  if (length(order)) {
    adjusted <- log_p[order] + log(length(order)) - log(seq_along(order))
    result[order] <- pmin(0, rev(cummin(rev(adjusted))))
  }
  result
}

stable_deseq <- function(result) {
  # The bound workflows fit the default two-sided normal Wald test. Respect
  # Cook's masking and DESeq2's choice of independent-filtering family.
  table <- finite_model_effects(as.data.frame(result))
  table$log_pvalue <- rep(NA_real_, nrow(table))
  valid <- !is.na(table$pvalue) & is.finite(table$stat)
  table$log_pvalue[valid] <- log(2) + pnorm(-abs(table$stat[valid]), log.p = TRUE)
  eligible <- !is.na(table$padj)
  table$log_padj <- rep(NA_real_, nrow(table))
  table$log_padj[eligible] <- log_bh(table$log_pvalue[eligible])
  table
}

stable_ql <- function(fit, coef) {
  tested <- edgeR::glmQLFTest(fit, coef = coef)
  table <- finite_model_effects(tested$table)
  table$log_pvalue <- log(table$PValue)
  tiny <- which(!is.na(table$PValue) & table$PValue < exp(-650))
  if (length(tiny)) {
    table$log_pvalue[tiny] <- pf(table$F[tiny],
      df1 = rep_len(tested$df.test, nrow(table))[tiny],
      df2 = rep_len(tested$df.total, nrow(table))[tiny],
      lower.tail = FALSE, log.p = TRUE)
    # edgeR's legacy QL test bounds its tail by a Poisson likelihood-ratio tail.
    if (!is.null(fit$df.residual.zeros)) {
      below_bound <- getFromNamespace(".isBelowPoissonBound", "edgeR")(fit)
      bound <- intersect(tiny, which(below_bound))
      if (length(bound)) {
        x <- fit[bound, ]
        poisson <- edgeR::glmFit(x$counts, design = x$design, offset = x$offset,
          weights = x$weights, start = x$unshrunk.coefficients, dispersion = 0)
        lr <- edgeR::glmLRT(poisson, coef = coef)
        table$log_pvalue[bound] <- pmax(table$log_pvalue[bound],
          pchisq(lr$table$LR, lr$df.test, lower.tail = FALSE, log.p = TRUE))
      }
    }
  }
  table
}

log_sum <- function(values) {
  largest <- max(values)
  if (is.infinite(largest)) return(largest)
  largest + log(sum(exp(values - largest)))
}

edge_exact_log <- function(y1, y2, dispersion, big.count, tail) {
  # edgeR's exact test conditions on q2q-adjusted counts. Reuse its ordinary
  # probabilities, and recompute the same rejection region for tiny tails.
  observed <- tail(y1, y2, dispersion, big.count)
  log_p <- log(observed)
  tiny <- which(!is.na(observed) & observed < exp(-650))
  if (!length(tiny)) return(log_p)
  n1 <- ncol(y1)
  n2 <- ncol(y2)
  count1 <- rowSums(y1)
  count2 <- rowSums(y2)
  s1 <- round(count1)
  s2 <- round(count2)
  dispersion <- rep_len(dispersion, length(s1))
  for (i in tiny) {
    n <- s1[i] + s2[i]
    phi <- dispersion[i]
    if (s1[i] > big.count && s2[i] > big.count) {
      total <- count1[i] + count2[i]
      mu <- total / (n1 + n2)
      a <- n1 * mu / (1 + phi * mu)
      b <- n2 / n1 * a
      left <- (count1[i] + 0.5) / total < qbeta(0.5, a, b)
      cut <- (count1[i] + if (left) 0.5 else -0.5) / total
      log_p[i] <- log(2) + pbeta(cut, a, b, lower.tail = left, log.p = TRUE)
    } else if (phi <= 0) {
      p <- n1 / (n1 + n2)
      if (p == 0.5) {
        log_p[i] <- log(2) + pbinom(min(s1[i], s2[i]), n, p, log.p = TRUE)
      } else if (n <= 10000) {
        masses <- dbinom(0:n, n, p, log = TRUE)
        log_p[i] <- log_sum(masses[masses <= masses[s1[i] + 1]])
      } else {
        # Match edgeR::binomTest's large unequal-Poisson-count approximation.
        k1 <- sum(s1[dispersion <= 0])
        k2 <- sum(s2[dispersion <= 0])
        test <- suppressWarnings(chisq.test(matrix(c(s1[i], s2[i], k1 - s1[i], k2 - s2[i]), 2, 2)))
        log_p[i] <- pchisq(test$statistic, test$parameter, lower.tail = FALSE, log.p = TRUE)
      }
    } else {
      mu <- n / (n1 + n2)
      x <- if (s1[i] < n1 * mu) 0:s1[i] else s1[i]:n
      masses <- dnbinom(x, size = n1 / phi, mu = n1 * mu, log = TRUE) +
        dnbinom(n - x, size = n2 / phi, mu = n2 * mu, log = TRUE)
      log_p[i] <- log(2) + log_sum(masses) -
        dnbinom(n, size = (n1 + n2) / phi, mu = n, log = TRUE)
    }
  }
  pmin(log_p, 0)
}

stable_exact <- function(model, pair) {
  # Override just the tail callback in a private copy of the installed driver.
  # This retains edgeR's normalization, equalization, dispersion and logFC.
  exact <- edgeR::exactTest
  environment(exact) <- new.env(parent = environment(exact))
  log_probs <- NULL
  environment(exact)$exactTestDoubleTail <- function(y1, y2, dispersion, big.count) {
    log_probs <<- edge_exact_log(y1, y2, dispersion, big.count, edgeR::exactTestDoubleTail)
    exp(log_probs)
  }
  table <- finite_model_effects(exact(model, pair = pair)$table)
  stopifnot(length(log_probs) == nrow(table))
  table$log_PValue <- log_probs
  table$log_FDR <- log_bh(log_probs)
  table$FDR <- exp(table$log_FDR)
  table
}

probability_columns <- function(table, columns) {
  table <- finite_model_effects(table)
  # Write a positive decimal for any probability that would underflow when
  # stored as a double. Keep the log columns for machine-readable comparisons.
  for (name in columns) {
    lp <- table[[paste0("log_", name)]]
    if (is.null(lp)) next
    tiny <- which(is.finite(lp) & lp < -650)
    if (!length(tiny)) next
    values <- as.character(table[[name]])
    exponent <- floor(lp[tiny] / log(10))
    values[tiny] <- sprintf("%.14ge%.0f", exp(lp[tiny] - exponent * log(10)), exponent)
    table[[name]] <- values
  }
  table
}
