# RNA expression analysis from gonads from _Poecilia spp_

**Last update:** 20261227
**Author:** MZF


## Question
Are there differentially expressed genes in testes among _P. parae_ male morphs?

## Data
- Testis 3′ RNA-seq: immaculata (n=4), parae (n=4), yellow (n=4), blue (n=3).
  One blue sample was excluded for too few reads.
- References: Blue autosomes and X plus each morph's male-specific Y region (MSY).
- Reads and genomes are not stored in this repository.

## Pipeline
| Step | Folder | Status |
|---|---|---|
| Quality control | `analysis/01_QC` | done |
| Adapter and quality trimming | `analysis/02_trimming` | done |
| Alignment to morph-specific references, gene counts | `analysis/03_alignments` | done |
| Differential expression, MSY and X analyses | `analysis/04_diffExpression` | preliminary |

Choices made: UTRs merged into exons, all isoforms kept, unique mappers only.

## Preliminary results (FDR < 0.05)
- 84 genes differ among morphs (shared autosomal and X genes).
- Pairwise comparisons range from 6 genes (parae vs blue) to 64 (immaculata vs blue).
- On the X, 6 of 459 tested genes differ among morphs.
- Total MSY expression differs among morphs (Kruskal-Wallis p = 0.027), highest in blue. MSY gene content differs.

## Next steps
- [ ] Check the strongest genes in the alignments
- [ ] Add functional annotation (gene names)
- [ ] Refine pipeline to analyze the piRNA data

----

## To Do
- [x] 20261229 compile/organize smallRNAseq reads
