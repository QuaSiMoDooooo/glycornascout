#!/usr/bin/env Rscript
# Purpose: Apply the paper DESeq2 normalization to independent RSEM expected counts
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
root <- if(length(args)) args[[1]] else '.'
x <- read.delim(gzfile(file.path(root,'result/rnaseq-rerun-counts.tsv.gz')),row.names=1,check.names=FALSE)
meta <- data.frame(condition=factor(c('mock','mock','exRNaseA','exRNaseA'),levels=c('mock','exRNaseA')),row.names=colnames(x))
dds <- DESeqDataSetFromMatrix(round(as.matrix(x)),meta,design=~condition)
dds <- DESeq(dds,quiet=TRUE)
write.table(counts(dds,normalized=TRUE),gzfile(file.path(root,'result/rnaseq-deseq2-normalized-counts.tsv.gz')),sep='\t',quote=FALSE,col.names=NA)
res <- as.data.frame(results(dds,contrast=c('condition','exRNaseA','mock')))
write.table(res,file.path(root,'result/rnaseq-deseq2-results.tsv'),sep='\t',quote=FALSE,col.names=NA)
write.table(data.frame(sample=colnames(x),size_factor=sizeFactors(dds)),file.path(root,'result/rnaseq-deseq2-size-factors.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(root,'config/r-session-info.txt'))
cat('DESeq2 genes:',nrow(dds),'padj<0.05:',sum(res$padj<0.05,na.rm=TRUE),'\n')
