#!/usr/bin/env Rscript
# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 02_plotDE_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Plot the results of 01_runDESeq2_V02.R (needs only ggplot2 and grid):
#   - PCA of all males, and of each pair of morphs
#   - Volcano plot per pair
#   - Heatmap of significant genes: LRT (all males) and per pair (top 50)
#   - UpSet plot of genes shared among the pairwise comparisons
#   In "A_vs_B", a positive fold change means higher in A (the first name).
#
#   Usage (on the server, after 01_runDESeq2_V02.R):
#     module load R/4.5.2 && Rscript 02_plotDE_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(grid)
})

project <- "/local/storage/Projects/gonad-RNAseq/00_gonads"
indir <- file.path(project, "analysis/04_diffExpression/data/01_runDESeq2_V02")
plotdir <- file.path(project, "analysis/04_diffExpression/plots/02_plotDE_V01")
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)
alpha <- 0.05
lfc_cut <- 1

obj <- readRDS(file.path(indir, "dds.rds"))
vsd <- obj$vsd
mat <- assay(vsd)
morph <- setNames(vsd$morph, colnames(vsd))
read_res <- function(name) read.delim(file.path(indir, paste0(name, ".tsv")))
pairs <- combn(levels(morph), 2, simplify = FALSE)
pair_names <- vapply(pairs, paste, "", collapse = "_vs_")
save_plot <- function(p, file, width = 7, height = 6) {
  ggsave(file.path(plotdir, file), p, width = width, height = height)
}

pca_plot <- function(ids, title, file) {
  v <- apply(mat[, ids], 1, var)
  top <- head(order(v, decreasing = TRUE), 500)
  pc <- prcomp(t(mat[top, ids]))
  pct <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  d <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], sample = ids, morph = morph[ids])
  save_plot(ggplot(d, aes(PC1, PC2, colour = morph, label = sample)) +
              geom_point(size = 3) + geom_text(vjust = -1, size = 3, show.legend = FALSE) +
              scale_x_continuous(expand = expansion(mult = 0.15)) +
              labs(title = title, x = paste0("PC1 (", pct[1], "%)"),
                   y = paste0("PC2 (", pct[2], "%)")) +
              theme_classic(), file)
}

heatmap_plot <- function(genes, ids, title, file) {
  if (length(genes) < 2) {
    message(title, ": fewer than 2 significant genes, no heatmap")
    return(invisible(NULL))
  }
  z <- t(scale(t(mat[genes, ids])))
  z[is.na(z)] <- 0
  d <- expand.grid(gene = genes, sample = ids)
  d$z <- as.vector(z)
  d$gene <- factor(d$gene, levels = genes[hclust(dist(z))$order])
  d$sample <- factor(d$sample, levels = ids[hclust(dist(t(z)))$order])
  d$morph <- morph[as.character(d$sample)]
  save_plot(ggplot(d, aes(sample, gene, fill = z)) + geom_tile() +
              facet_grid(. ~ morph, scales = "free_x", space = "free_x") +
              scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                                   name = "row z-score") +
              labs(title = title, x = NULL, y = NULL) +
              theme_minimal(base_size = 9) +
              theme(axis.text.x = element_text(angle = 90, vjust = 0.5)),
            file, width = 8, height = max(4, 0.13 * length(genes) + 2))
}

pca_plot(colnames(mat), "All males", "PCA_allMales.pdf")

lrt <- read_res("LRT_morph")
heatmap_plot(lrt$gene_id[which(lrt$padj < alpha)], colnames(mat),
             "Genes differing among morphs (LRT)", "heatmap_LRT.pdf")

sig_sets <- list()
for (i in seq_along(pairs)) {
  name <- pair_names[i]
  ids <- colnames(mat)[morph %in% pairs[[i]]]
  res <- read_res(name)
  sig <- res$gene_id[which(res$padj < alpha)]   # already sorted by padj
  sig_sets[[name]] <- sig

  pca_plot(ids, name, paste0("PCA_", name, ".pdf"))
  heatmap_plot(head(sig, 50), ids, paste0(name, ": top significant genes"),
               paste0("heatmap_", name, ".pdf"))

  res <- res[!is.na(res$padj), ]
  res$class <- "not significant"
  hit <- res$padj < alpha & abs(res$log2FoldChange_shrunk) > lfc_cut
  res$class[hit & res$log2FoldChange_shrunk > 0] <- paste("higher in", pairs[[i]][1])
  res$class[hit & res$log2FoldChange_shrunk < 0] <- paste("higher in", pairs[[i]][2])
  res$class[res$padj < alpha & !hit] <- "significant, |log2FC| <= 1"
  colours <- setNames(c("grey75", "grey40", "#b2182b", "#2166ac"),
                      c("not significant", "significant, |log2FC| <= 1",
                        paste("higher in", pairs[[i]])))
  save_plot(ggplot(res, aes(log2FoldChange_shrunk, -log10(padj), colour = class)) +
              geom_point(size = 1) + scale_colour_manual(values = colours, name = NULL) +
              geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
              geom_hline(yintercept = -log10(alpha), linetype = "dashed") +
              labs(title = name, x = "shrunk log2 fold change", y = "-log10 adjusted p") +
              theme_classic(), paste0("volcano_", name, ".pdf"))
}

# --- UpSet plot: each bar counts genes significant in exactly that combination --
genes <- unique(unlist(sig_sets))
if (length(genes) == 0) {
  message("No significant genes, no UpSet plot")
} else {
  member <- sapply(sig_sets, function(s) genes %in% s)
  member <- matrix(member, nrow = length(genes), dimnames = list(genes, pair_names))
  key <- apply(member, 1, function(r) paste(as.integer(r), collapse = ""))
  n <- sort(table(key), decreasing = TRUE)
  combos <- names(n)
  bars <- data.frame(combo = factor(combos, levels = combos), n = as.vector(n))
  labels <- paste0(pair_names, " (", colSums(member), ")")
  dots <- expand.grid(combo = combos, set = seq_along(pair_names), stringsAsFactors = FALSE)
  dots$on <- substr(dots$combo, dots$set, dots$set) == "1"
  dots$combo <- factor(dots$combo, levels = combos)
  dots$set <- factor(labels[dots$set], levels = rev(labels))

  top <- ggplot(bars, aes(combo, n)) + geom_col() + geom_text(aes(label = n), vjust = -0.3, size = 3) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = "genes") + theme_classic() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  bottom <- ggplot(dots, aes(combo, set)) + geom_point(aes(colour = on), size = 3) +
    geom_line(data = dots[dots$on, ], aes(group = combo)) +
    scale_colour_manual(values = c("FALSE" = "grey85", "TRUE" = "black"), guide = "none") +
    labs(x = NULL, y = NULL) + theme_minimal() +
    theme(axis.text.x = element_blank(), panel.grid = element_blank())

  g_top <- ggplotGrob(top)
  g_bottom <- ggplotGrob(bottom)
  widths <- unit.pmax(g_top$widths, g_bottom$widths)   # line up the two panels
  g_top$widths <- g_bottom$widths <- widths
  pdf(file.path(plotdir, "upset_pairwise.pdf"), width = max(9, 0.35 * length(combos) + 4), height = 6)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(2, 1), "null"))))
  for (row in 1:2) {
    pushViewport(viewport(layout.pos.row = row))
    grid.draw(list(g_top, g_bottom)[[row]])
    popViewport()
  }
  invisible(dev.off())
}
message("Plots written to ", plotdir)
