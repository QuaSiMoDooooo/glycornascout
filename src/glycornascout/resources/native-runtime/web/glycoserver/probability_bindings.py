"""Attach log probability calculations to the task-local native adapters."""
from pathlib import Path
import shutil

from .replicate_bindings import copy_adapter, replace


R_SOURCE = '''script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(script_path), "probability.R"))
'''


def source_helper(path):
    text = path.read_text(encoding='utf-8')
    lines = text.splitlines(keepends=True)
    index = next(i for i, line in enumerate(lines) if line.strip() and not line.startswith('#'))
    lines.insert(index, R_SOURCE)
    path.write_text(''.join(lines), encoding='utf-8')


def bind_probability(folder: Path, pipeline: str, *, native_source: Path | None = None) -> bool:
    if pipeline == 'cell24':
        from .cell24_bindings import bind_cell24_probability
        bind_cell24_probability(folder)
        return True
    if pipeline not in {'surface', 'merr', 'ont', 'rpal', 'vegf', 'ev'}:
        return False
    copy_adapter(folder, 'probability.R')
    frozen = native_source is not None
    if frozen and pipeline in {'surface', 'ev'}:
        relative = ('scripts/10_deseq2_pbmc.R' if pipeline == 'surface'
                    else 'main/03-differential-compare/script/fit-edger.R')
        external = native_source / relative
        local = folder / external.name
        if local.is_symlink():
            raise ValueError(f'Statistical adapter must be task-local: {local.name}')
        shutil.copyfile(external, local)
        source_helper(local)
        if pipeline == 'surface':
            replace(local, 'res_df <- as.data.frame(res)', 'res_df <- stable_deseq(res)')
            replace(local, 'write.table(res_df,',
                    'write.table(probability_columns(res_df, c("pvalue", "padj")),')
            return True
        else:
            replace(folder/'cohort-analysis.py', f"self.source/'{relative}'",
                    f"Path(__file__).with_name('{local.name}')")
            replace(local, """et <- exactTest(d, pair = c("input", "enriched"))
tt <- topTags(et, n = Inf, sort.by = "none")$table""",
                    'tt <- stable_exact(d, pair = c("input", "enriched"))')
            replace(local, "  FDR = tt$FDR,", "  FDR = tt$FDR,\n  log_pvalue = tt$log_PValue,\n  log_FDR = tt$log_FDR,")
            replace(local, '  result,\n  file.path(outdir, "edger-results.tsv"),',
                    '  probability_columns(result, c("pvalue", "FDR")),\n  file.path(outdir, "edger-results.tsv"),')
    if pipeline == 'surface':
        return True  # replicate-fishseq.R already consumes probability.R
    filename = {
        'merr': 'merr-deseq2.R', 'ont': 'ont-edger.R',
        'rpal': 'rpal-enrichment.R', 'vegf': 'vegf-deseq2.R',
    }.get(pipeline)
    if filename is None:
        return frozen and pipeline == 'ev'
    path = folder/filename
    source_helper(path)
    if pipeline == 'merr':
        marker, model = ('result', 'dds') if frozen else ('table', 'model')
        replace(path, f"{marker} <- as.data.frame(results({model}, contrast",
                f"{marker} <- stable_deseq(results({model}, contrast")
        replace(path, 'write.table(result,', 'write.table(probability_columns(result, c("pvalue", "padj")),')
    elif pipeline == 'ont':
        marker, model, indent = ('result', 'y', '  ') if frozen else ('table', 'model', '    ')
        replace(path, f"{indent}test <- exactTest({model}, pair = c('negCtrl', 'IP'))\n"
                f"{indent}{marker} <- topTags(test, n = Inf, sort.by = 'none')$table",
                f"{indent}{marker} <- stable_exact({model}, pair = c('negCtrl', 'IP'))")
        replace(path, "'logCPM', 'PValue', 'FDR')]",
                "'logCPM', 'PValue', 'FDR', intersect(c('log_PValue', 'log_FDR'), names(result)))]")
        text = path.read_text(encoding='utf-8')
        for item in ('result', 'nonzero'):
            if f'write.table({item},' in text:
                replace(path, f'write.table({item},',
                        f'write.table(probability_columns({item}, c("PValue", "FDR")),')
    elif pipeline == 'rpal':
        if frozen:
            replace(path, '-log2(ctrl / ip)', 'log2(ip) - log2(ctrl)')
        marker, model = ('res', 'dds') if frozen else ('table', 'model')
        replace(path, f"{marker} <- as.data.frame(results({model}, contrast",
                f"{marker} <- stable_deseq(results({model}, contrast")
        # Ensure both individual contrasts have these columns even when one
        # fit is descriptive, so merge gives them the usual _pI/_cI suffixes.
        replace(path, "    res$transcript_id <- rownames(res)",
                """    if (is.null(res$log_pvalue)) {
      res$log_pvalue <- res$log_padj <- rep(NA_real_, nrow(res))
    }
    res$transcript_id <- rownames(res)""")
        replace(path, "  res$pval_delta <- pnorm(-res$z_delta, mean = 0, sd = null_sd)\n"
                "  res$padj_delta <- p.adjust(res$pval_delta, method = 'BH')",
                """  res$log_pval_delta <- pnorm(-res$z_delta, mean = 0, sd = null_sd, log.p = TRUE)
  res$log_pval_delta[!is.finite(res$z_delta)] <- NA_real_
  res$log_padj_delta <- log_bh(res$log_pval_delta)
  res$pval_delta <- exp(res$log_pval_delta)
  res$padj_delta <- exp(res$log_padj_delta)""")
        replace(path, 'res$padj_delta < 0.05', 'res$log_padj_delta < log(0.05)')
        text = path.read_text(encoding='utf-8')
        text = text.replace('-log10(fr$padj_pI)', '-fr$log_padj_pI / log(10)')
        path.write_text(text, encoding='utf-8')
        columns = 'c("pvalue_pI", "padj_pI", "pvalue_cI", "padj_cI", "pval_delta", "padj_delta")'
        replace(path, 'write.csv(res, file.path(d, paste0(', 'write.csv(probability_columns(res, c("pvalue", "padj")), file.path(d, paste0(')
        for item, filename in [('res','wald-all'), ('tp','wald-tp'), ('directional','wald-directional')]:
            replace(path, f"write.csv({item}, file.path(d, '{filename}.csv')",
                    f"write.csv(probability_columns({item}, {columns}), file.path(d, '{filename}.csv')")
        sites = folder/'rpal-sites.R'
        source_helper(sites)
        if frozen:
            replace(sites, "pvalue = tt$P.Value, padj = tt$adj.P.Val)",
                    """pvalue = tt$P.Value, padj = tt$adj.P.Val)
        result$log_pvalue <- log(2) + pt(-abs(fit$t[, 1]), fit$df.total, log.p = TRUE)
        result$log_padj <- log_bh(result$log_pvalue)""")
        else:
            replace(sites, "padj = NA_real_, hit = FALSE)",
                "padj = NA_real_, log_pvalue = NA_real_, log_padj = NA_real_, hit = FALSE)")
            replace(sites, """            result[usable, c('logOR', 't', 'pvalue', 'padj')] <- tt[, c('logFC', 't', 'P.Value', 'adj.P.Val')]""",
                """            result[usable, c('logOR', 't', 'pvalue', 'padj')] <- tt[, c('logFC', 't', 'P.Value', 'adj.P.Val')]
            result$log_pvalue[usable] <- log(2) + pt(-abs(fit$t[, 1]), fit$df.total, log.p = TRUE)
            result$log_padj[usable] <- log_bh(result$log_pvalue[usable])""")
        replace(sites, "write.csv(result,", 'write.csv(probability_columns(result, c("pvalue", "padj")),')
        replace(sites, "write.csv(result[result$hit, ],",
                'write.csv(probability_columns(result[result$hit, ], c("pvalue", "padj")),')
    elif pipeline == 'vegf':
        replace(path, 'mean(log2(sf_cI[input_samples] / sf_pI[input_samples]))',
                'mean(log2(sf_cI[input_samples]) - log2(sf_pI[input_samples]))')
        replace(path, 'log2(mean(sf_cI) / mean(sf_pI))',
                'log2(mean(sf_cI)) - log2(mean(sf_pI))')
        marker, model = ('res', 'dds') if frozen else ('table', 'model')
        replace(path, f'{marker} <- results({model}, contrast = c("condition", cond_b, cond_a))',
                f'{marker} <- stable_deseq(results({model}, contrast = c("condition", cond_b, cond_a)))')
        replace(path, '        padj = res$padj,',
                '''        padj = res$padj,
        log_pvalue = if (is.null(res$log_pvalue)) NA_real_ else res$log_pvalue,
        log_padj = if (is.null(res$log_padj)) NA_real_ else res$log_padj,''')
        # Keep the original directional tail definition and empirical null.
        text = path.read_text(encoding='utf-8')
        start = text.index('combined$pval_centered <-')
        end = text.index('\ncombined$padj_centered <- p.adjust', start)
        end = text.index('\n', end + 1)
        text = text[:start] + '''combined$log_pval_centered <- if (!is.finite(sd_null) || sd_null <= 0) NA_real_ else ifelse(
    !is.finite(combined$z_centered), NA,
    ifelse(combined$z_centered > 0, log(2) + pnorm(-combined$z_centered / sd_null, log.p = TRUE), 0)
)
combined$log_padj_centered <- log_bh(combined$log_pval_centered)
combined$pval_centered <- exp(combined$log_pval_centered)
combined$padj_centered <- exp(combined$log_padj_centered)''' + text[end:]
        text = text.replace('combined$padj_centered < ', 'combined$log_padj_centered < log(')
        # Existing parameter binding supplies one numeric threshold on this line.
        prefix, match, suffix = text.partition('combined$log_padj_centered < log(')
        if match:
            cutoff, rest = suffix.split(' &', 1)
            text = prefix + match + cutoff + ') &' + rest
        columns = 'c("pvalue_pI", "padj_pI", "pvalue_cI", "padj_cI", "pval_centered", "padj_centered")'
        for item in ('combined', 'res_pI', 'res_cI'):
            text = text.replace(f'write.table({item},', f'write.table(probability_columns({item}, {columns}),')
        path.write_text(text, encoding='utf-8')
    return True
