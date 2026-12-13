#!/usr/bin/env Rscript
# DESeq2 on STAR/featureCounts gene counts (published downstream branch).
suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})
WL <- "/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour"
CNT <- file.path(WL, "data/counts")
RES <- file.path(WL, "result")
FIG <- file.path(WL, "figure")
smap <- read.delim(file.path(WL, "metadata/sample-map.tsv"), stringsAsFactors = FALSE)

files <- file.path(CNT, paste0(smap$srr, ".counts.txt"))
names(files) <- smap$srr
ok <- file.exists(files)
if (!all(ok)) stop("missing featureCounts files: ", paste(smap$srr[!ok], collapse = ","))

lst <- lapply(files, function(f) {
  x <- read.delim(f, comment.char = "#", stringsAsFactors = FALSE)
  setNames(x[[ncol(x)]], x$Geneid)
})
mat <- do.call(cbind, lst)
mode(mat) <- "integer"
coldata <- data.frame(row.names = smap$srr, cell_type = factor(smap$cell_type),
                      rep = factor(smap$rep))
stopifnot(identical(rownames(coldata), colnames(mat)))

keep <- rowSums(mat >= 5) >= 3
mat <- mat[keep, ]
cat("genes retained:", nrow(mat), "\n")

dds <- DESeqDataSetFromMatrix(mat, coldata, ~ cell_type)
dds <- DESeq(dds)
vsd <- vst(dds, blind = FALSE)

write.table(counts(dds, normalized = TRUE), file.path(RES, "deseq2_normalized_counts.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)
write.table(assay(vsd), file.path(RES, "deseq2_vst.tsv"), sep = "\t", quote = FALSE, col.names = NA)

pca <- prcomp(t(assay(vsd)), center = TRUE, scale. = FALSE)
pd <- data.frame(pca$x[, 1:3], sample = colnames(vsd), cell_type = coldata$cell_type)
write.table(pd, file.path(RES, "deseq2_pca.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pv <- round(100 * summary(pca)$importance[2, 1:3], 1)

p <- ggplot(pd, aes(PC1, PC2, colour = cell_type, label = sample)) +
  geom_point(size = 3) + geom_text(vjust = -0.8, size = 2.5, show.legend = FALSE) +
  scale_colour_manual(values = c(B = "#1f70a9", T = "#ea7827", HSPC = "#83639f",
                                 NK = "#449945", Monocyte = "#c22f2f")) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) +
  theme_bw(base_size = 10) + theme(panel.grid = element_blank())
ggsave(file.path(FIG, "fig6_deseq2_pca.png"), p, width = 5, height = 4, dpi = 300)

cat("DESeq2 branch done\n")
