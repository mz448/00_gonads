# Handoff note

Date: 2026-12-27. Author: MZF.
For a new Claude Code session. Read this together with `config/AGENTS.md`.

## Working rules
- Read and write only inside `/local/storage/Projects/gonad-RNAseq/00_gonads`. Ask before using any other path.
  Earlier permissions to read outside folders do not carry over.
- `data/` is read-only.
- Do not run pipelines or jobs. Write scripts for review; the user launches them.
  Some steps run through Slurm, others directly on the server.
- `analysis/##_stepName/` holds `scripts/`, `data/` and `plots/`, each with a `tmp/`.
- Script names: `##_nameOfTheScript_V##.nn`, starting at V01. Every change goes into a new version.
  Numbering restarts in each analysis folder.
- `scripts/tmp/` holds archived versions. Move a script there only when asked.
- First line by type: bash `#!/usr/bin/env bash`, Slurm `#!/bin/bash -l`,
  R `#!/usr/bin/env Rscript`, Python `#!/usr/bin/env python3`. Then this header:

```
# DATE: YYYYMMDD
# AUTHOR: MZF
# SCRIPT: ##_xxxxxx_V##.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   ...
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
```

- Reports go in the step's `plots/` folder as `##_camelCaseName.md` (at most 3 words), when asked for.

## Question
Are there differentially expressed genes in testes among _P. parae_ male morphs?

## Data and references
- Testis 3' RNA-seq: immaculata 4, parae 4, yellow 4, blue 3 males. `ppar_b_3` excluded (too few reads).
- Trimmed reads: `analysis/02_trimming/data/trimmed/reads`.
- References: `data/genomes/BlueX_MSY_refs/` (Blue autosomes, X = `Parae_12`, mitochondrion, each morph's MSY).
  See its `README.md`. 23,468 genes are shared by all four; MSY genes differ.

## Decisions
- Each male is aligned to its own morph's reference; unique mappers only.
- UTRs are merged into exons (the BRAKER GTFs list them separately).
- All isoforms are kept.
- Counts use the forward-strand column.
- The current GTFs are kept; the poly(A)-extended ones added only 0.6 points of assigned reads.

## Current scripts
| Folder | Script |
|---|---|
| `analysis/03_alignments/scripts` | `00_getRelevantFiles_V06.sh`, `01_makeStarIndex_V03.sh`, `02_runSTAR_V05.sh`, `03_getCounts_V02.sh`, `04_compareIsoforms_V01.py` |
| `analysis/04_diffExpression/scripts` | `01_runDESeq2_V02.R`, `02_plotDE_V01.R`, `03_exploreMSY_V01.R`, `04_testMSYtotal_V01.R`, `05_runDESeq2_Xchrom_V01.R` |

R scripts need a module loaded. The default R 4.0.5 fails at the `apeglm` step.

## Results so far (preliminary, FDR < 0.05)
- 84 genes differ among morphs (shared genes).
- Pairwise: immaculata vs blue 64, yellow vs blue 25, parae vs yellow 16, immaculata vs yellow 15,
  immaculata vs parae 14, parae vs blue 6.
- MSY: total expression differs among morphs (Kruskal-Wallis p = 0.027), highest in blue.
  Gene content differs too, so this is not evidence of regulation.
- X: 6 of 459 tested genes differ. Strongest: `Blue_g13221`, `Blue_g12472`, `Blue_g12451`.

## Reports
- `analysis/03_alignments/plots/`: `01_unassignedReads.md`, `02_extendedUtrs.md`, `03_isoformComparison.md`
- `analysis/04_diffExpression/plots/`: `01_xChromResults.md`

## Open issues
- The three strong X genes are not checked for mapping artifacts.
- PCA and figures are not reviewed.
- Reference bias is possible: autosomes and X are Blue's.
- The X-side PAR boundary is unknown.
- No gene names (functional annotation).
- The script headers name R 4.5.2, but the V02 and X results were run with R 4.2.3.
- One unannotated, repetitive locus (`Parae_04`, 24.755-24.775 Mb) collects many reads.
- `progress.md` lists piRNA data analysis as a to-do. A README draft was proposed; the user will edit it.
