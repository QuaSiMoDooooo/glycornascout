# Purpose: Bind repeat-aware statistics to isolated native task templates
# Created: 2026-12-03
# Creator: Quasimodo
# Last modified: 2026-12-08
"""Adapt executed templates without editing their registered sources."""
from __future__ import annotations

import hashlib
import json
import re
import shutil
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent


def replace(path: Path, old: str, new: str) -> None:
    """Replace one exact native fragment and fail loudly when it moves."""
    if path.is_symlink():
        raise ValueError(f'Replicate adapter must be a task-local file: {path.name}')
    text = path.read_text(encoding='utf-8')
    if text.count(old) != 1:
        raise ValueError(f'Replicate binding changed in {path.name}: {old[:75]}')
    path.write_text(text.replace(old, new), encoding='utf-8')


def copy_adapter(folder: Path, name: str) -> None:
    target = folder/name
    if target.is_symlink():
        raise ValueError(f'Replicate adapter must be a task-local file: {name}')
    shutil.copyfile(HERE/name, target)


def bind_cell24(folder: Path) -> None:
    path = folder/'cell24-analysis.py'
    original = path.read_text(encoding='utf-8')
    start = original.index("            if len(inputs) != 1 or len(group) < 2:")
    end = original.index('                selected = result.loc[', start)
    patch = """            from web_replicates import cell24_result, capture_libraries
            for condition, captures in capture_libraries(group):
                sid = condition
                inp = ';'.join(inputs)
                result = cell24_result(runner, matrix, totals, captures, inputs, policy,
                                       statistics, bh).join(annotation)
"""
    text = original[:start] + patch + original[end:]
    path.write_text(text, encoding='utf-8')
    replace(path, 'purified_mapped=totals[sid], input_mapped=totals[inp],',
            'purified_mapped=sum(totals[s] for s in captures), '
            'input_mapped=sum(totals[s] for s in inputs),')
    replace(path, "test='right-tail Fisher exact; BH within each comparison across all prefiltered sequences',",
            "test='One-versus-one: right-tail Fisher exact. Replicated: edgeR quasi-likelihood. "
            "BH within each comparison.',")
    replace(path, 'supplied library count within each species', 'independent library count within the submitted group')
    copy_adapter(folder, 'replicate-cell24.R')
    copy_adapter(folder, 'probability.R')


def bind_scoops(path: Path) -> None:
    """Keep native quantification and defer candidate selection to the shared converter."""
    source = path.read_text(encoding='utf-8')
    start = source.index('        groups=list(identification_groups(self.rows));',
                         source.index('    def scoops(self):'))
    end = source.index('\n    def ', start)
    if "self.dest/'heprna-candidates.tsv'" not in source[start:end]:
        raise ValueError('Native SCOOPS candidate output binding changed')
    path.write_text(source[:start] + "        self.group_matrix(self.rows, 'scoops')\n" + source[end:],
                    encoding='utf-8')


def bind_rpal_enrichment(path: Path) -> None:
    # User groups own their Input libraries, regardless of the label.
    source = path.read_text(encoding='utf-8')
    start = source.index("  reused_input <- grepl('low-input'")
    end = source.index('  stopifnot(all(sm$library_name', start)
    path.write_text(source[:start] + '  reused_input <- FALSE\n' + source[end:], encoding='utf-8')
    replace(path, "  keep <- rowSums(counts[, cd$condition == 'Input', drop = FALSE] > 0) >= 2 & rowSums(counts[, cd$condition == 'IP', drop = FALSE] > 0) >= 2",
            "  input_min <- ceiling(0.5 * sum(cd$condition == 'Input'))\n"
            "  ip_min <- ceiling(0.5 * sum(cd$condition == 'IP'))\n"
            "  keep <- rowSums(counts[, cd$condition == 'Input', drop = FALSE] > 0) >= input_min & rowSums(counts[, cd$condition == 'IP', drop = FALSE] > 0) >= ip_min")
    replace(path, """    dds <- DESeqDataSetFromMatrix(countData = counts[, selected, drop = FALSE], colData = cc, design = ~ replicate + condition)
    sizeFactors(dds) <- sf[selected]
    dds <- DESeq(dds, fitType = 'local', quiet = TRUE)
    res <- as.data.frame(results(dds, contrast = c('condition', contrast)))
    res$transcript_id <- rownames(res)""",
            """    replicated <- nlevels(cc$replicate) > 1L
    design <- if (replicated) model.matrix(~ replicate + condition, data = cc) else NULL
    rank <- if (replicated) qr(design)$rank else 0L
    estimable <- replicated && rank == ncol(design) && nrow(cc) > rank
    fitted <- if (estimable) tryCatch({
      dds <- DESeqDataSetFromMatrix(countData = counts[, selected, drop = FALSE],
                                    colData = cc, design = ~ replicate + condition)
      sizeFactors(dds) <- sf[selected]
      model <- DESeq(dds, fitType = 'local', quiet = TRUE)
      table <- as.data.frame(results(model, contrast = c('condition', contrast)))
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
    res$transcript_id <- rownames(res)""")
    replace(path, """  corrections <- vapply(levels(cd$replicate), function(rep) {
    ip <- sf[cd$replicate == rep & cd$condition == 'IP']
    ctrl <- sf[cd$replicate == rep & cd$condition == 'Control']
    stopifnot(length(ip) == 1, length(ctrl) == 1)
    -log2(ctrl / ip)
  }, numeric(1))""",
            """  corrections <- vapply(levels(cd$replicate), function(rep) {
    ip <- sf[cd$replicate == rep & cd$condition == 'IP']
    ctrl <- sf[cd$replicate == rep & cd$condition == 'Control']
    if (length(ip) == 1 && length(ctrl) == 1) log2(ip) - log2(ctrl) else NA_real_
  }, numeric(1))
  corrections <- corrections[is.finite(corrections)]""")
    replace(path, "  correction <- mean(corrections)",
            "  correction <- if (length(corrections)) mean(corrections) else 0")


def bind_rpal_sites(path: Path) -> None:
    original = path.read_text(encoding='utf-8')
    start = original.index('def memberships(rows):')
    end = original.index('def read_pileup(', start)
    memberships = """def memberships(rows):
    pairs = collections.defaultdict(dict)
    for row in rows:
        if row['condition'] not in {'IP', 'Input'}:
            continue
        pair = pairs[(row['species'], row['cohort'], row['replicate'])]
        if row['condition'] in pair:
            raise ValueError('Duplicate rPAL biological pair condition')
        pair[row['condition']] = row
    groups = collections.defaultdict(list)
    for (species, cohort, replicate), pair in pairs.items():
        if set(pair) == {'Input', 'IP'}:
            groups[(species, cohort)].extend((pair['Input'], pair['IP']))
    return groups


"""
    path.write_text(original[:start] + memberships + original[end:], encoding='utf-8')
    replace(path, "    kcol,ncol,min_pairs=('total_variant','depth_raw',4) if test=='total' else ('SGID','total_variant',2)",
            "    pair_count = combined.index.get_level_values('pair_id').nunique()\n"
            "    kcol,ncol,min_pairs=('total_variant','depth_raw',pair_count) if test=='total' else ('SGID','total_variant',(pair_count + 1)//2)")
    # The paired denominator is the count of submitted complete biological pairs,
    # including any pair for which there is no retained pileup at any position.
    replace(path, 'def paired_matrices(combined,test):', 'def paired_matrices(combined,test,pair_count):')
    replace(path, "    pair_count = combined.index.get_level_values('pair_id').nunique()\n", '')
    replace(path, 'delta,weight,minimum=paired_matrices(combined,test)',
            'delta,weight,minimum=paired_matrices(combined,test,len(rows)//2)')
    replace(path, "scope='source human cellular supergroups; other species only with explicit source variant_super_group'",
            "scope='Within submitted group, matched Input/IP pairs'")
    r_path = path.with_name('rpal-sites.R')
    script = r_path.read_text(encoding='utf-8')
    start = script.index('        col_keep <- colSums(W > 0) > 0')
    end = script.index('\n    }\n    write.csv(result,', start)
    adjusted = """        usable <- rowSums(W > 0) >= 2L
        result <- data.frame(chr_pos = rownames(D), logOR = rowSums(D * W) / rowSums(W),
                             t = NA_real_, pvalue = NA_real_, padj = NA_real_, hit = FALSE)
        if (any(usable)) {
            columns <- colSums(W[usable, , drop = FALSE] > 0) > 0
            delta <- D[usable, columns, drop = FALSE]
            weight <- W[usable, columns, drop = FALSE]
            design <- matrix(1, nrow = ncol(delta), ncol = 1)
            fit <- limma::lmFit(delta, design, weights = weight)
            fit$Amean <- rowMeans(D[usable, colSums(W > 0) > 0, drop = FALSE])
            fit <- limma::eBayes(fit, trend = TRUE, legacy = TRUE)
            tt <- limma::topTable(fit, coef = 1, number = Inf, sort.by = 'none')
            result[usable, c('logOR', 't', 'pvalue', 'padj')] <- tt[, c('logFC', 't', 'P.Value', 'adj.P.Val')]
        }
        threshold <- if (test == 'total') log(2) else log(1.25)
        result$hit <- !is.na(result$padj) & result$padj < .05 & result$logOR > threshold
        status <- if (all(usable)) 'tested' else if (any(usable)) 'tested_and_descriptive' else 'descriptive'
        summary[[test]] <- data.frame(super_group=sg, test=test, tested=sum(usable), hits=sum(result$hit), status=status)"""
    r_path.write_text(script[:start] + adjusted + script[end:], encoding='utf-8')


def bind_rpal_rna_selection(path: Path) -> None:
    """Restrict the RNA model manifest without dropping quantification columns."""
    call = (
        "self.execute(['Rscript',Path(__file__).with_name('rpal-enrichment.R'),"
        "workspace,'raw','enrichment'])"
    )
    text = path.read_text(encoding='utf-8')
    matches = [
        indent for indent in ('        ', '            ')
        if text.count(indent + call) == 1
    ]
    if not matches:
        raise ValueError(
            'Replicate binding changed in rpal cohort-analysis.py: '
            'rpal-enrichment call'
        )
    indent = max(matches, key=len)
    replacement = (
        f"{indent}rna_rows=web_replicates.rpal_rna_rows(self)\n"
        f"{indent}if rna_rows:\n"
        f"{indent}    rna_manifests=web_replicates.rpal_rna_manifest("
        "manifests,self.rows,rna_rows)\n"
        f"{indent}    runtime.write_table("
        "workspace/'main/config/GSE308686_sample_manifest.tsv', rna_manifests)\n"
        f"{indent}    {call}\n"
        f"{indent}else:\n"
        f"{indent}    web_replicates.empty_rpal_rna_outputs("
        "self.dest/'enrichment/no-complete-rna-set')\n"
    )
    path.write_text(text.replace(indent + call, replacement), encoding='utf-8')


def bind_vegf(path: Path) -> None:
    replace(path, """    dds <- DESeq(dds, quiet = TRUE)
    res <- results(dds, contrast = c("condition", cond_b, cond_a))
    list(dds = dds, res = res, samples = s)""",
            """    estimable <- nrow(s) - nlevels(droplevels(s$condition)) >= 2
    fitted <- if (estimable) tryCatch({
        model <- DESeq(dds, quiet = TRUE)
        table <- results(model, contrast = c("condition", cond_b, cond_a))
        list(dds = model, res = table, model_status = "statistical")
    }, error = function(error) {
        message("VEGF DESeq2 model unavailable; returning descriptive effects: ",
                conditionMessage(error))
        NULL
    }) else NULL
    if (is.null(fitted)) {
        dds <- if (all(is.finite(sizeFactors(dds))) && all(sizeFactors(dds) > 0)) dds else estimateSizeFactors(dds)
        norm <- counts(dds, normalized = TRUE)
        a <- rowMeans(norm[, s$condition == cond_a, drop = FALSE])
        b <- rowMeans(norm[, s$condition == cond_b, drop = FALSE])
        res <- data.frame(baseMean = rowMeans(norm),
                          log2FoldChange = log2(b + 0.5) - log2(a + 0.5),
                          lfcSE = NA_real_, stat = NA_real_,
                          pvalue = NA_real_, padj = NA_real_,
                          row.names = rownames(norm))
        res <- as(res, "DataFrame")
        status <- "descriptive"
    } else {
        dds <- fitted$dds
        res <- fitted$res
        status <- fitted$model_status
    }
    list(dds = dds, res = res, samples = s, estimable = estimable,
         model_status = status)""")
    text = path.read_text(encoding='utf-8')
    for source_minimum in ('== 3L', '>= 2L'):
        marker = f"stopifnot(nrow(input_meta) {source_minimum}, !anyDuplicated(input_meta$replicate))"
        if marker in text:
            replace(path, marker, "stopifnot(nrow(input_meta) >= 1L, !anyDuplicated(input_meta$replicate))")
            break
    else:
        raise ValueError('VEGF input-library binding changed')
    replace(path, "sd_null <- sd(central)",
            "sd_null <- if (pI$estimable && cI$estimable && length(central) >= 2L) sd(central) else NA_real_")
    replace(path, """combined$pval_centered <- ifelse(
    is.na(combined$z_centered), NA,
    ifelse(combined$z_centered > 0,
           2 * pnorm(-combined$z_centered / sd_null), 1)
)""",
            """combined$pval_centered <- if (!is.finite(sd_null) || sd_null <= 0) NA_real_ else ifelse(
    is.na(combined$z_centered), NA,
    ifelse(combined$z_centered > 0,
           2 * pnorm(-combined$z_centered / sd_null), 1)
)""")


def bind_merr(path: Path) -> None:
    replace(path, """  dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = ~ condition)
  dds <- DESeq(dds, parallel = FALSE, quiet = FALSE)
  result <- as.data.frame(results(dds, contrast = c('condition', spec[3], spec[4]), alpha = 0.05))""",
            """  dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = ~ condition)
  model_estimable <- nrow(meta) - nlevels(meta$condition) >= 2
  fitted <- if (model_estimable) tryCatch({
    model <- DESeq(dds, parallel = FALSE, quiet = FALSE)
    table <- as.data.frame(results(model, contrast = c('condition', spec[3], spec[4]), alpha = 0.05))
    table$model_status <- 'statistical'
    list(dds = model, result = table)
  }, error = function(error) {
    message('MERR DESeq2 model unavailable; returning descriptive effects: ',
            conditionMessage(error))
    NULL
  }) else NULL
  if (is.null(fitted)) {
    dds <- estimateSizeFactors(dds)
    norm_counts <- counts(dds, normalized = TRUE)
    case_cols <- meta$condition == spec[3]
    control_cols <- meta$condition == spec[4]
    lfc <- log2(rowMeans(norm_counts[, case_cols, drop = FALSE]) + 0.5) -
         log2(rowMeans(norm_counts[, control_cols, drop = FALSE]) + 0.5)
    result <- data.frame(baseMean = rowMeans(norm_counts), log2FoldChange = lfc,
                         lfcSE = NA_real_, stat = NA_real_, pvalue = NA_real_, padj = NA_real_)
    result$model_status <- 'descriptive'
  } else {
    dds <- fitted$dds
    result <- fitted$result
  }""")


def bind_ont(path: Path) -> None:
    # The frozen contrast has four libraries. Preserve edgeR's inclusive
    # minimum total of 3, while scaling that diagnostic gate with the contrast.
    replace(path, 'min.count = 1, min.total.count = 3',
            'min.count = 1, min.total.count = 0.75 * ncol(counts)')
    replace(path, "stopifnot(!anyNA(group), all(table(group) >= 2), !anyDuplicated(tab$feature_id))",
            "stopifnot(!anyNA(group), all(table(group) >= 1), !anyDuplicated(tab$feature_id))")
    replace(path, """  y <- calcNormFactors(y, method = 'TMM')
  y <- estimateDisp(y, design = model.matrix(~group), robust = TRUE)
  test <- exactTest(y, pair = c('negCtrl', 'IP'))
  result <- topTags(test, n = Inf, sort.by = 'none')$table
  result$feature_id <- rownames(result)""",
            """  model_estimable <- length(group) - nlevels(group) >= 2
  normalized <- tryCatch(
    calcNormFactors(y, method = 'TMM'),
    error = function(error) {
      message('ONT TMM normalization unavailable; using library-size CPM: ',
              conditionMessage(error))
      y
    }
  )
  fit <- if (model_estimable) tryCatch({
    model <- estimateDisp(normalized, design = model.matrix(~group), robust = TRUE)
    test <- exactTest(model, pair = c('negCtrl', 'IP'))
    table <- topTags(test, n = Inf, sort.by = 'none')$table
    list(y = model, result = table, dispersion = model$common.dispersion)
  }, error = function(error) {
    message('ONT edgeR model unavailable; returning descriptive effects: ',
            conditionMessage(error))
    NULL
  }) else NULL
  if (is.null(fit)) {
    y <- normalized
    logcpm <- cpm(y, log = TRUE, prior.count = 0.125)
    control <- group == 'negCtrl'
    capture <- group == 'IP'
    result <- data.frame(
      logFC = rowMeans(logcpm[, capture, drop = FALSE]) -
              rowMeans(logcpm[, control, drop = FALSE]),
      logCPM = rowMeans(logcpm),
      PValue = NA_real_,
      FDR = NA_real_
    )
    dispersion <- NA_real_
  } else {
    y <- fit$y
    result <- fit$result
    dispersion <- fit$dispersion
  }
  result$feature_id <- rownames(result)""")
    replace(path, "             common_dispersion = y$common.dispersion,",
            "             common_dispersion = dispersion,")


def bind_ev(path: Path) -> None:
    replace(path, "self.execute(['Rscript',self.source/'main/03-differential-compare/script/fit-edger.R',path,meta,self.dest/(species+'-edger')])",
            "self.execute(['Rscript',Path(__file__).with_name('replicate-edger.R'),path,meta,self.dest/(species+'-edger'),"
            "self.c['parameters']['web_parameters']['log2fc'],self.c['parameters']['web_parameters']['p_value']])")


def bind_surface(path: Path, adapter: str) -> None:
    """Replace both sealed model branches with the Test vs Control adapter."""
    source = path.read_text(encoding='utf-8')
    branch = re.search(r"(?m)^            if assay=='surface-seq':\n(?: {16}[^\n]+\n){2}"
                       r"            else:self\.execute\([^\n]+10_deseq2_pbmc\.R[^\n]+\n", source)
    if branch is None:
        raise ValueError('Surface Test vs Control binding changed in the task snapshot')
    replace(path, branch.group(),
            "            if assay != 'surface-fishseq':\n"
            "                raise ValueError('Surface requires Test and Control libraries')\n"
            "            parameters = self.c['parameters']['web_parameters']\n"
            f"            self.execute(['Rscript',Path(__file__).with_name({adapter!r}),manifest,cohort,\n"
            "                          self.dest/tag,str(parameters['pbmc_alpha']),'~condition',\n"
            "                          str(parameters['pbmc_log2fc'])])\n")


def bind_surface_fold(path: Path) -> None:
    replace(path, 'design_formula <- if (length(args) >= 5) args[[5]] else "~condition"',
            'design_formula <- if (length(args) >= 5) args[[5]] else "~condition"\n'
            'minimum_log2fc <- if (length(args) >= 6) as.numeric(args[[6]]) else 1')
    source = path.read_text(encoding='utf-8')
    for pattern, replacement in (
        (r'res_df\$log2FoldChange > [0-9.]+', 'res_df$log2FoldChange > minimum_log2fc'),
        (r'res_df\$log2FoldChange < -[0-9.]+', 'res_df$log2FoldChange < -minimum_log2fc'),
        (r'abs\(res_df\$log2FoldChange\) > [0-9.]+', 'abs(res_df$log2FoldChange) > minimum_log2fc'),
    ):
        source, count = re.subn(pattern, replacement, source)
        if count != 1:
            raise ValueError(f'Surface fold cutoff binding changed in {path.name}')
    path.write_text(source, encoding='utf-8')


def bind_cell21_effect_size(folder: Path) -> None:
    replace(folder/'cell21-analysis.py',
            "lfc=round(math.log2((erpm+cohort.c['parameters']['pseudocount'])/\n"
            "                                           (irpm+cohort.c['parameters']['pseudocount'])),2)",
            "pseudocount = cohort.c['parameters']['pseudocount']\n"
            "                        lfc = round(math.log2(erpm + pseudocount) - math.log2(irpm + pseudocount), 2)")


def bind_cohort_effect_calculations(folder: Path) -> None:
    """Replace older direct ratios in copies of the shared Cohort runner."""
    path = folder/'cohort-analysis.py'
    if path.is_symlink():
        raise ValueError(f'Effect adapter must be a task-local file: {path.name}')
    text = original = path.read_text(encoding='utf-8')
    # Templates carry different subsets of the shared Cohort methods. The
    # older SCOOPS methods occur both at module level and inside Cohort.
    text = text.replace(
        "with np.errstate(divide='ignore'):fc=np.log2(adjusted[:,:2].mean(axis=1)/(adjusted[:,2:].mean(axis=1)+1))",
        'fc, fold_status = log2_ratio(adjusted[:,:2].mean(axis=1), adjusted[:,2:].mean(axis=1) + 1)')
    if text != original:
        text = text.replace("'log2FC':fc,'background':background,",
                            "'log2FC':fc,'fold_change_status':fold_status,'background':background,")
    if n := text.count('fold=np.divide(rpm[sid].to_numpy(),rpm[inp].to_numpy(),'):
        changes = (
            ("fold=np.divide(rpm[sid].to_numpy(),rpm[inp].to_numpy(),out=np.full(len(m),np.inf),where=rpm[inp].to_numpy()!=0)",
             'ratio = ratio_columns(rpm[sid].to_numpy(), rpm[inp].to_numpy())'),
            ('fold[(rpm[inp]==0)&(rpm[sid]==0)]=np.nan', 'passes_fold = fold_at_least(ratio, 4)'),
            ("'fold':fold[i],'pvalue':p[i],'FDR':q[i],'enriched':q[i]<.05 and fold[i]>=4}",
             "**{field: values[i] for field, values in ratio.items()},'pvalue':p[i],'FDR':q[i],'enriched':q[i]<.05 and passes_fold[i]}"),
            ("['sequence','cohort','comparison','fold','pvalue','FDR','enriched']",
             "['sequence','cohort','comparison','fold','ratio_log2fc','fold_change_status','pvalue','FDR','enriched']"),
        )
        for old, new in changes:
            if text.count(old) != n:
                raise ValueError(f'Native Cohort effect binding changed: {old}')
            text = text.replace(old, new)
    if text != original:
        copy_adapter(folder, 'effect_size.py')
        text = text.replace(
            'import numpy as np\n',
            'import numpy as np\nfrom effect_size import fold_at_least, log2_ratio, ratio_columns\n', 1)
        compile(text, str(path), 'exec')
        path.write_text(text, encoding='utf-8')


def _digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bind_task(directory, design) -> None:
    pid = design['pipeline_id']
    if pid == 'scoops' and design.get('example_mode') == 'quick-demo':
        return
    frozen = design.get('sample_source') == 'literature-validation'
    recompute_example = frozen and design.get('example_mode') == 'de-novo'
    if pid != 'scoops' and not recompute_example and (not design.get('comparison_plan') or frozen):
        return
    directory = Path(directory)
    config_path = directory/'config.yaml'
    cfg = yaml.safe_load(config_path.read_text(encoding='utf-8'))
    snapshot = directory/'native-template'
    folder = snapshot/'main/src'
    if folder.is_symlink() or any(item.is_symlink() for item in folder.iterdir()):
        raise ValueError('Replicate analysis requires task-local script copies')
    from glycoserver.probability_bindings import bind_probability
    if recompute_example and pid != 'scoops':
        if pid == 'surface':
            # The frozen example retains its original model, count matrix and DESeq2 design.
            from glycoserver.parameter_contract import surface_parameters
            cfg['parameters']['web_parameters'] = surface_parameters(cfg['parameters']['web_parameters'])
            bind_surface(folder/'cohort-analysis.py', '10_deseq2_pbmc.R')
        bind_probability(folder, pid, native_source=Path(cfg['source_workflow']))
        if pid == 'surface':
            bind_surface_fold(folder/'10_deseq2_pbmc.R')
        if pid == 'cell21':
            bind_cell21_effect_size(folder)
    else:
        copy_adapter(folder, 'replicate_runtime.py')
        copy_adapter(folder, 'probability.py')
        copy_adapter(folder, 'effect_size.py')
        (folder/'web_replicates.py').write_bytes((HERE/'replicate_runtime.py').read_bytes())
        cohort = folder/'cohort-analysis.py'
        marker = "if __name__=='__main__':main()"
        replace(cohort, marker, 'import web_replicates\n\n'+marker)
        if pid == 'cell24':
            bind_cell24(folder)
        elif pid == 'cell21':
            replace(folder/'cell21-analysis.py', 'if len(signals)<2:', 'if not signals:')
            replace(folder/'cell21-analysis.py',
                    'GSE136967 source analysis requires at least two original replicates per condition',
                    'Cell21 requires at least one RT-stop library per condition')
            bind_cell21_effect_size(folder)
        elif pid == 'surface':
            from glycoserver.parameter_contract import surface_parameters
            cfg['parameters']['web_parameters'] = surface_parameters(cfg['parameters']['web_parameters'])
            bind_surface(cohort, 'replicate-fishseq.R')
            copy_adapter(folder, 'replicate-fishseq.R')
        elif pid == 'merr':
            bind_merr(folder/'merr-deseq2.R')
        elif pid == 'ont':
            bind_ont(folder/'ont-edger.R')
        elif pid == 'vegf':
            bind_vegf(folder/'vegf-deseq2.R')
        elif pid == 'scoops':
            bind_scoops(cohort)
        elif pid == 'rpal':
            bind_rpal_enrichment(folder/'rpal-enrichment.R')
            bind_rpal_sites(folder/'rpal-sites.py')
            bind_rpal_rna_selection(cohort)
        elif pid == 'ev':
            bind_ev(cohort)
            copy_adapter(folder, 'replicate-edger.R')
        bind_probability(folder, pid)
    bind_cohort_effect_calculations(folder)
    if pid == 'surface':
        (folder/'surface-el4.R').unlink(missing_ok=True)
    cfg['web_design'] = design
    provenance = cfg['web_provenance']
    before = provenance['original_payload_sha256']
    after = {str(path.relative_to(snapshot)): _digest(path)
             for path in snapshot.rglob('*') if path.is_file()}
    changes = {name: {'before': before.get(name), 'after': value}
               for name, value in after.items() if before.get(name) != value}
    provenance.update(task_payload_sha256=after, task_changes=changes)
    config_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding='utf-8')
    receipt_path = directory/'task-binding.json'
    receipt = json.loads(receipt_path.read_text(encoding='utf-8'))
    receipt.update(config_sha256=_digest(config_path), task_changes=changes)
    receipt_path.write_text(json.dumps(receipt, indent=2)+'\n', encoding='utf-8')
