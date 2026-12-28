#!/usr/bin/env Rscript
# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 04_testMSYtotal_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Test whether total MSY expression differs among P. parae male morphs.
#   Total = summed CPM of each male's own-morph MSY genes.
#   - Kruskal-Wallis test across the four morphs
#   - Dunn's pairwise tests, corrected for six comparisons
#     (Benjamini-Hochberg, Holm and Bonferroni)
#   MSY gene content differs among morphs, so a difference in total output is
#   not evidence that any gene is differentially regulated.
#
#   Usage (on the server, after 03_getCounts_V02.sh):
#     module load R/4.5.2 && Rscript 04_testMSYtotal_V01.R
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
project <- "/local/storage/Projects/gonad-RNAseq/00_gonads"
indir <- file.path(project, "analysis/03_alignments/data/counts")
outdir <- file.path(project, "analysis/04_diffExpression/data/04_testMSYtotal_V01")
plotdir <- file.path(project, "analysis/04_diffExpression/plots/04_testMSYtotal_V01")
morphs <- c("immaculata", "parae", "yellow", "blue")

totals <- do.call(rbind, lapply(morphs, function(m) {
  tab <- read.delim(file.path(indir, paste0("MSY_", m, ".tsv")), check.names = FALSE)
  counts <- tab[grep("_count$", names(tab))]
  cpm <- tab[grep("_CPM$", names(tab))]
  data.frame(sample = sub("_count$", "", names(counts)), morph = m, MSY_genes = nrow(tab),
             total_count = unname(colSums(counts)), total_CPM = unname(colSums(cpm)))
}))
totals$morph <- factor(totals$morph, levels = morphs)

# --- Kruskal-Wallis -----------------------------------------------------------
kw <- kruskal.test(total_CPM ~ morph, data = totals)
n <- nrow(totals)
kw_tab <- data.frame(test = "Kruskal-Wallis, total MSY CPM", n = n,
                     chi_squared = unname(kw$statistic), df = unname(kw$parameter),
                     p_value = kw$p.value,
                     # effect size: share of rank variation explained by morph
                     epsilon_squared = unname(kw$statistic) / (n - 1))

# --- Dunn's test (ranks over all males, tie-corrected) ------------------------
r <- rank(totals$total_CPM)
ties <- table(totals$total_CPM)
variance <- n * (n + 1) / 12 - sum(ties^3 - ties) / (12 * (n - 1))
dunn <- do.call(rbind, lapply(combn(morphs, 2, simplify = FALSE), function(p) {
  a <- totals$morph == p[1]
  b <- totals$morph == p[2]
  z <- (mean(r[a]) - mean(r[b])) / sqrt(variance * (1 / sum(a) + 1 / sum(b)))
  data.frame(comparison = paste0(p[1], "_vs_", p[2]),
             median_CPM_first = median(totals$total_CPM[a]),
             median_CPM_second = median(totals$total_CPM[b]),
             z = z, p_value = 2 * pnorm(-abs(z)))
}))
for (method in c("BH", "holm", "bonferroni")) {
  dunn[[paste0("p_", method)]] <- p.adjust(dunn$p_value, method = method)
}
dunn <- dunn[order(dunn$p_value), ]

print(totals, row.names = FALSE)
print(kw_tab, row.names = FALSE)
print(dunn, row.names = FALSE)

# --- Write --------------------------------------------------------------------
suppressPackageStartupMessages(library(ggplot2))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)
write_tab <- function(tab, file) {
  write.table(tab, file.path(outdir, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tab(totals, "MSY_total_per_male.tsv")
write_tab(kw_tab, "kruskal_wallis.tsv")
write_tab(dunn, "dunn_pairwise.tsv")

p <- ggplot(totals, aes(morph, total_CPM, colour = morph)) +
  geom_point(position = position_jitter(width = 0.08, height = 0, seed = 1), size = 3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, colour = "black", linewidth = 0.3) +
  labs(title = "Total MSY expression per male",
       subtitle = paste0("Kruskal-Wallis p = ", signif(kw$p.value, 2)),
       x = NULL, y = "summed CPM of own-morph MSY genes") +
  theme_classic() + theme(legend.position = "none")
ggsave(file.path(plotdir, "MSY_total_KW.pdf"), p, width = 6, height = 5)
