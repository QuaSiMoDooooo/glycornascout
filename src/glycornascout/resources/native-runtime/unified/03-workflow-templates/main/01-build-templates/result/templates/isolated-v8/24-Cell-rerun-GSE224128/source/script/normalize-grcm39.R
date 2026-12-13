#!/usr/bin/env Rscript
# Purpose: Normalize all four GRCm39 STAR gene-count libraries with paper DESeq2 method
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
suppressPackageStartupMessages(library(DESeq2))
root <- commandArgs(trailingOnly=TRUE)[[1]]
runs <- c('SRR23286303','SRR23286302','SRR23286301','SRR23286300')
tables <- lapply(runs,function(s)read.delim(file.path(root,'data/grcm39',paste0(s,'.ReadsPerGene.out.tab')),header=FALSE,skip=4))
stopifnot(all(vapply(tables,function(x)identical(x$V1,tables[[1]]$V1),logical(1))))
x <- do.call(cbind,lapply(tables,function(x)x$V2))
colnames(x) <- runs;rownames(x) <- tables[[1]]$V1
meta <- data.frame(condition=factor(c('mock','mock','exRNaseA','exRNaseA'),levels=c('mock','exRNaseA')),row.names=runs)
dds <- DESeqDataSetFromMatrix(x,meta,design=~condition)
dds <- DESeq(dds,quiet=TRUE)
write.table(x,gzfile(file.path(root,'result/grcm39-raw-counts.tsv.gz')),sep='\t',quote=FALSE,col.names=NA)
write.table(counts(dds,normalized=TRUE),gzfile(file.path(root,'result/grcm39-deseq2-normalized-counts.tsv.gz')),sep='\t',quote=FALSE,col.names=NA)
res <- as.data.frame(results(dds,contrast=c('condition','exRNaseA','mock')))
write.table(res,file.path(root,'result/grcm39-deseq2-results.tsv'),sep='\t',quote=FALSE,col.names=NA)
write.table(data.frame(sample=runs,size_factor=sizeFactors(dds)),file.path(root,'result/grcm39-deseq2-size-factors.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(root,'config/grcm39-r-session-info.txt'))
cat('GRCm39 DESeq2 genes:',nrow(dds),'padj<0.05:',sum(res$padj<0.05,na.rm=TRUE),'\n')
