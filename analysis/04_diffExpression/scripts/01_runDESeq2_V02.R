#!/usr/bin/env Rscript
# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 01_runDESeq2_V02.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Differential expression in testes among P. parae male morphs
#   (shared Blue autosome + X genes):
#   - Likelihood ratio test: any difference among the four morphs
#   - Six pairwise Wald contrasts (BH FDR < 0.05) with apeglm-shrunk fold changes
#   - Up/down counts and gene lists with |log2FC| > 1
#   - Saved R objects for 02_plotDE_V01.R
#   In "A_vs_B", a positive fold change means higher in A (the first name).
#
#   Usage (on the server, after 03_getCounts_V02.sh):
#     module load R/4.5.2 && Rscript 01_runDESeq2_V02.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
})

project <- "/local/storage/Projects/gonad-RNAseq/00_gonads"
align <- file.path(project, "analysis/03_alignments/data")
outdir <- file.path(project, "analysis/04_diffExpression/data/01_runDESeq2_V02")
listdir <- file.path(outdir, "gene_lists")
dir.create(listdir, recursive = TRUE, showWarnings = FALSE)
alpha <- 0.05
lfc_cut <- 1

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

write_tab <- function(tab, path) {
  write.table(tab, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
as_table <- function(res) {
  tab <- data.frame(gene_id = rownames(res), as.data.frame(res))
  tab[order(tab$padj), ]
}

# --- Any difference among morphs ---------------------------------------------
lrt <- DESeq(dds, test = "LRT", reduced = ~ 1)
# The LRT p-value covers all morphs; a single fold change would be misleading
lrt_tab <- as_table(results(lrt, alpha = alpha)[, c("baseMean", "stat", "pvalue", "padj")])
write_tab(lrt_tab, file.path(outdir, "LRT_morph.tsv"))
summary_tab <- data.frame(test = "LRT_morph", tested = sum(!is.na(lrt_tab$padj)),
                          significant = sum(lrt_tab$padj < alpha, na.rm = TRUE),
                          up_lfc1 = NA, down_lfc1 = NA, unshrunk_lfc1 = NA)

# --- Pairwise contrasts -------------------------------------------------------
wald <- DESeq(dds)
for (pair in combn(levels(samples$morph), 2, simplify = FALSE)) {
  name <- paste0(pair[1], "_vs_", pair[2])
  res <- results(wald, contrast = c("morph", pair[1], pair[2]), alpha = alpha)

  # apeglm needs a model coefficient, so make the second morph the reference
  rel <- wald
  rel$morph <- relevel(rel$morph, ref = pair[2])
  rel <- nbinomWaldTest(rel)
  shrunk <- lfcShrink(rel, coef = paste0("morph_", pair[1], "_vs_", pair[2]),
                      type = "apeglm", quiet = TRUE)

  res$log2FoldChange_shrunk <- shrunk[rownames(res), "log2FoldChange"]
  tab <- as_table(res)
  write_tab(tab, file.path(outdir, paste0(name, ".tsv")))

  sig <- tab[!is.na(tab$padj) & tab$padj < alpha, ]
  big <- sig[abs(sig$log2FoldChange_shrunk) > lfc_cut, ]
  write_tab(big, file.path(listdir, paste0(name, "_padj0.05_lfc1.tsv")))
  summary_tab <- rbind(summary_tab, data.frame(
    test = name, tested = sum(!is.na(tab$padj)), significant = nrow(sig),
    up_lfc1 = sum(big$log2FoldChange_shrunk > 0),
    down_lfc1 = sum(big$log2FoldChange_shrunk < 0),
    unshrunk_lfc1 = sum(abs(sig$log2FoldChange) > lfc_cut)))
}

write_tab(summary_tab, file.path(outdir, "DE_summary.tsv"))
write_tab(data.frame(gene_id = rownames(wald), counts(wald, normalized = TRUE), check.names = FALSE),
          file.path(outdir, "normalized_counts.tsv"))
saveRDS(list(dds = wald, vsd = vst(wald, blind = TRUE)), file.path(outdir, "dds.rds"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
print(summary_tab)
