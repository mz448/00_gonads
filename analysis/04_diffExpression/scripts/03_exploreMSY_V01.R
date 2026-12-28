#!/usr/bin/env Rscript
# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 03_exploreMSY_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Describe expression of each morph's MSY genes (no statistical test):
#   - Per gene: counts and CPM in every male of that morph
#   - Per male: total MSY reads and CPM, compared across morphs
#   MSY gene IDs differ among morphs, so genes are not matched between them.
#   A male is only measured on the MSY of its own morph.
#
#   Usage (on the server, after 03_getCounts_V02.sh):
#     module load R/4.5.2 && Rscript 03_exploreMSY_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
suppressPackageStartupMessages(library(ggplot2))

project <- "/local/storage/Projects/gonad-RNAseq/00_gonads"
indir <- file.path(project, "analysis/03_alignments/data/counts")
outdir <- file.path(project, "analysis/04_diffExpression/data/03_exploreMSY_V01")
plotdir <- file.path(project, "analysis/04_diffExpression/plots/03_exploreMSY_V01")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)
morphs <- c("immaculata", "parae", "yellow", "blue")

# One row per gene and male
read_msy <- function(morph) {
  tab <- read.delim(file.path(indir, paste0("MSY_", morph, ".tsv")), check.names = FALSE)
  ids <- sub("_count$", "", grep("_count$", names(tab), value = TRUE))
  do.call(rbind, lapply(ids, function(s) {
    data.frame(morph = morph, sample = s, gene_id = tab$gene_id,
               count = tab[[paste0(s, "_count")]], CPM = tab[[paste0(s, "_CPM")]])
  }))
}
long <- do.call(rbind, lapply(morphs, read_msy))
long$morph <- factor(long$morph, levels = morphs)

write_tab <- function(tab, file) {
  write.table(tab, file.path(outdir, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tab(long, "MSY_long.tsv")

# --- Per gene -----------------------------------------------------------------
per_gene <- do.call(rbind, lapply(split(long, list(long$morph, long$gene_id), drop = TRUE), function(d) {
  data.frame(morph = d$morph[1], gene_id = d$gene_id[1], males = nrow(d),
             males_detected = sum(d$count > 0), total_count = sum(d$count),
             mean_CPM = mean(d$CPM), sd_CPM = sd(d$CPM))
}))
per_gene <- per_gene[order(per_gene$morph, -per_gene$mean_CPM), ]
write_tab(per_gene, "MSY_per_gene.tsv")

pdf(file.path(plotdir, "MSY_genes_by_morph.pdf"), width = 8, height = 7)
for (m in morphs) {
  d <- long[long$morph == m, ]
  d$gene_id <- factor(d$gene_id, levels = rev(per_gene$gene_id[per_gene$morph == m]))
  print(ggplot(d, aes(CPM, gene_id, colour = sample)) +
          geom_point(position = position_jitter(height = 0.2, width = 0), size = 2) +
          scale_x_continuous(trans = "log1p", breaks = c(0, 1, 3, 10, 30, 100)) +
          labs(title = paste("MSY genes of", m, "males"), x = "CPM (log scale)", y = NULL) +
          theme_bw())
}
invisible(dev.off())

# --- Per male -----------------------------------------------------------------
per_male <- aggregate(cbind(count, CPM) ~ sample + morph, data = long, FUN = sum)
detected <- aggregate(count > 0 ~ sample + morph, data = long, FUN = sum)
names(detected)[3] <- "genes_detected"
per_male <- merge(per_male, detected)
per_male$MSY_genes <- as.vector(table(long$sample)[per_male$sample])
per_male <- per_male[order(per_male$morph, per_male$sample), ]
write_tab(per_male, "MSY_per_male.tsv")

p <- ggplot(per_male, aes(morph, CPM, colour = morph)) +
  geom_point(position = position_jitter(width = 0.08, height = 0), size = 3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, colour = "black", linewidth = 0.3) +
  labs(title = "Total MSY expression per male",
       subtitle = "Each morph has a different set of MSY genes",
       x = NULL, y = "summed CPM of own-morph MSY genes") +
  theme_classic() + theme(legend.position = "none")
ggsave(file.path(plotdir, "MSY_total_per_male.pdf"), p, width = 6, height = 5)

print(per_male, row.names = FALSE)
