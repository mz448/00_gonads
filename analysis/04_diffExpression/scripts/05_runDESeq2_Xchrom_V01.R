#!/usr/bin/env Rscript
# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 05_runDESeq2_Xchrom_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Differential expression among P. parae male morphs for genes on the X
#   chromosome (Parae_12 of the BlueX references; includes the PAR):
#   - Size factors and dispersions come from all shared genes
#   - Likelihood ratio test and six pairwise contrasts on X genes only,
#     with BH correction within the X (FDR < 0.05)
#   - Results plotted along the X
#   In "A_vs_B", a positive fold change means higher in A (the first name).
#
#   Usage (on the server, after 03_getCounts_V02.sh):
#     module load R/4.5.2 && Rscript 05_runDESeq2_Xchrom_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(ggplot2)
})

project <- "/local/storage/Projects/gonad-RNAseq/00_gonads"
align <- file.path(project, "analysis/03_alignments/data")
gtf <- file.path(project, "data/genomes/BlueX_MSY_refs/BlueX_ParaeMSY/BlueX_ParaeMSY.braker_utr.gtf")
outdir <- file.path(project, "analysis/04_diffExpression/data/05_runDESeq2_Xchrom_V01")
plotdir <- file.path(project, "analysis/04_diffExpression/plots/05_runDESeq2_Xchrom_V01")
chrX <- "Parae_12"
alpha <- 0.05

# Gene positions on the X (the shared genes are identical in all four references)
ann <- read.delim(gtf, header = FALSE, comment.char = "#", quote = "")
ann <- ann[ann$V1 == chrX & ann$V3 == "gene", ]
xpos <- data.frame(gene_id = sub('.*gene_id "([^"]+)".*', "\\1", ann$V9),
                   start = ann$V4, end = ann$V5)

counts <- as.matrix(read.delim(file.path(align, "counts/shared_counts.tsv"),
                               row.names = 1, check.names = FALSE))
samples <- read.delim(file.path(align, "samples_males.tsv"), row.names = 1)
samples <- samples[colnames(counts), ]
samples$morph <- factor(samples$morph, levels = c("immaculata", "parae", "yellow", "blue"))
stopifnot(!anyNA(samples$morph))

dds <- DESeqDataSetFromMatrix(counts, samples, design = ~ morph)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
isX <- rownames(dds) %in% xpos$gene_id
message("X genes: ", nrow(xpos), " annotated, ", sum(isX), " tested")

add_pos <- function(res) {
  tab <- data.frame(gene_id = rownames(res), as.data.frame(res))
  tab <- merge(tab, xpos, by = "gene_id")
  tab[order(tab$padj), ]
}

# --- Any difference among morphs ----------------------------------------------
lrt <- DESeq(dds, test = "LRT", reduced = ~ 1)
# results() on the X subset applies filtering and BH correction within the X
lrt_tab <- add_pos(results(lrt[isX, ], alpha = alpha))
lrt_tab$log2FoldChange <- lrt_tab$lfcSE <- NULL   # no single fold change in an LRT
summary_tab <- data.frame(test = "LRT_morph", tested = sum(!is.na(lrt_tab$padj)),
                          significant = sum(lrt_tab$padj < alpha, na.rm = TRUE),
                          up = NA, down = NA)

# --- Pairwise contrasts --------------------------------------------------------
wald <- DESeq(dds)
pair_tabs <- list()
for (pair in combn(levels(samples$morph), 2, simplify = FALSE)) {
  name <- paste0(pair[1], "_vs_", pair[2])
  res <- results(wald[isX, ], contrast = c("morph", pair[1], pair[2]), alpha = alpha)
  rel <- wald
  rel$morph <- relevel(rel$morph, ref = pair[2])
  rel <- nbinomWaldTest(rel)
  shrunk <- lfcShrink(rel, coef = paste0("morph_", pair[1], "_vs_", pair[2]),
                      type = "apeglm", quiet = TRUE)   # prior from all genes
  res$log2FoldChange_shrunk <- shrunk[rownames(res), "log2FoldChange"]
  tab <- add_pos(res)
  pair_tabs[[name]] <- data.frame(comparison = name, tab)
  sig <- !is.na(tab$padj) & tab$padj < alpha
  summary_tab <- rbind(summary_tab, data.frame(
    test = name, tested = sum(!is.na(tab$padj)), significant = sum(sig),
    up = sum(sig & tab$log2FoldChange > 0), down = sum(sig & tab$log2FoldChange < 0)))
}
all_pairs <- do.call(rbind, pair_tabs)
print(summary_tab, row.names = FALSE)

# --- Write ----------------------------------------------------------------------
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)
write_tab <- function(tab, file) {
  write.table(tab, file.path(outdir, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tab(lrt_tab, "X_LRT_morph.tsv")
for (name in names(pair_tabs)) write_tab(pair_tabs[[name]], paste0("X_", name, ".tsv"))
write_tab(summary_tab, "X_DE_summary.tsv")
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))

lrt_plot <- lrt_tab[!is.na(lrt_tab$padj), ]
p <- ggplot(lrt_plot, aes((start + end) / 2e6, -log10(padj), colour = padj < alpha)) +
  geom_point(size = 1.5) + geom_hline(yintercept = -log10(alpha), linetype = "dashed") +
  scale_colour_manual(values = c("FALSE" = "grey60", "TRUE" = "#b2182b"), guide = "none") +
  labs(title = "X genes differing among morphs (LRT)", x = "position on X (Mb)",
       y = "-log10 adjusted p") +
  theme_classic()
ggsave(file.path(plotdir, "X_position_LRT.pdf"), p, width = 10, height = 4)

pair_plot <- all_pairs[!is.na(all_pairs$padj), ]
pair_plot$comparison <- factor(pair_plot$comparison, levels = names(pair_tabs))
p <- ggplot(pair_plot, aes((start + end) / 2e6, log2FoldChange_shrunk, colour = padj < alpha)) +
  geom_point(size = 0.8) + geom_hline(yintercept = 0, colour = "grey30") +
  scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "#b2182b"),
                      name = "FDR < 0.05") +
  facet_wrap(~ comparison, ncol = 1) +
  labs(x = "position on X (Mb)", y = "shrunk log2 fold change (first vs second)") +
  theme_bw()
ggsave(file.path(plotdir, "X_position_pairs.pdf"), p, width = 10, height = 12)

p <- ggplot(pair_plot, aes(log2FoldChange_shrunk, -log10(padj), colour = padj < alpha)) +
  geom_point(size = 1) + geom_hline(yintercept = -log10(alpha), linetype = "dashed") +
  scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "#b2182b"), guide = "none") +
  facet_wrap(~ comparison, ncol = 3) +
  labs(x = "shrunk log2 fold change", y = "-log10 adjusted p") + theme_bw()
ggsave(file.path(plotdir, "X_volcano.pdf"), p, width = 10, height = 7)
