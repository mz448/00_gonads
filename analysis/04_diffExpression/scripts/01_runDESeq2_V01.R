#!/usr/bin/env Rscript
# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 01_runDESeq2_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Test for differential expression in testes among P. parae male morphs
#   (shared Blue autosome + X genes; MSY genes are reported separately):
#   - PCA and sample-distance heatmap
#   - Likelihood ratio test: any difference among the four morphs
#   - Six pairwise Wald contrasts, BH FDR < 0.05
#
#   Usage (on the server, after 03_getCounts_V02.sh):
#     module load R/4.5.2 && Rscript 04_runDESeq2_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
suppressPackageStartupMessages(library(DESeq2))

project <- "/local/storage/Projects/gonad-RNAseq/00_gonads"
align <- file.path(project, "analysis/03_alignments/data")
outdir <- file.path(project, "analysis/04_diffExpression/data")
plotdir <- file.path(project, "analysis/04_diffExpression/plots")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)
alpha <- 0.05

counts <- as.matrix(read.delim(file.path(align, "counts/shared_counts.tsv"),
                               row.names = 1, check.names = FALSE))
samples <- read.delim(file.path(align, "samples_males.tsv"), row.names = 1)
samples <- samples[colnames(counts), ]
samples$morph <- factor(samples$morph, levels = c("immaculata", "parae", "yellow", "blue"))
stopifnot(!anyNA(samples$morph))

dds <- DESeqDataSetFromMatrix(counts, samples, design = ~ morph)
# Keep genes with >= 10 reads in at least 3 males (size of the smallest group)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
message("Genes tested: ", nrow(dds))

# --- Sample-level QC ---------------------------------------------------------
vsd <- vst(dds, blind = TRUE)
pdf(file.path(plotdir, "sampleQC.pdf"), width = 8, height = 7)
pca <- plotPCA(vsd, intgroup = "morph", returnData = TRUE)
pct <- round(100 * attr(pca, "percentVar"))
plot(pca$PC1, pca$PC2, col = as.integer(pca$morph), pch = 19,
     xlab = paste0("PC1 (", pct[1], "%)"), ylab = paste0("PC2 (", pct[2], "%)"),
     main = "PCA, 500 most variable genes")
text(pca$PC1, pca$PC2, labels = pca$name, pos = 3, cex = 0.7, xpd = NA)
legend("topright", legend = levels(pca$morph), col = seq_along(levels(pca$morph)), pch = 19)
heatmap(as.matrix(dist(t(assay(vsd)))), symm = TRUE, margins = c(8, 8),
        main = "Sample distances")

# --- Any difference among morphs ---------------------------------------------
save_res <- function(res, name) {
  tab <- as.data.frame(res[order(res$padj), ])
  write.table(data.frame(gene_id = rownames(tab), tab), file.path(outdir, paste0(name, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  data.frame(test = name, tested = sum(!is.na(tab$padj)),
             significant = sum(tab$padj < alpha, na.rm = TRUE))
}

lrt <- DESeq(dds, test = "LRT", reduced = ~ 1)
lrt_res <- results(lrt, alpha = alpha)
# The LRT p-value covers all morphs; a single fold change would be misleading
lrt_res <- lrt_res[, c("baseMean", "stat", "pvalue", "padj")]
summary_tab <- save_res(lrt_res, "LRT_morph")

# --- Pairwise contrasts -------------------------------------------------------
# log2FoldChange is positive when expression is higher in the first morph named
wald <- DESeq(dds)
plotDispEsts(wald)
for (pair in combn(levels(samples$morph), 2, simplify = FALSE)) {
  res <- results(wald, contrast = c("morph", pair[1], pair[2]), alpha = alpha)
  name <- paste0(pair[1], "_vs_", pair[2])
  summary_tab <- rbind(summary_tab, save_res(res, name))
  plotMA(res, alpha = alpha, main = name)
}
invisible(dev.off())

write.table(summary_tab, file.path(outdir, "DE_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene_id = rownames(wald), counts(wald, normalized = TRUE), check.names = FALSE),
            file.path(outdir, "normalized_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
print(summary_tab)
