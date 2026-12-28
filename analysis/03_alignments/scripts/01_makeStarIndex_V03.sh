#!/bin/bash -l
#SBATCH --job-name=MakeStarIndexes
#SBATCH --mail-user=mz448@cornell.edu
#SBATCH --mail-type=ALL
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=100G
#SBATCH --partition=regular
#SBATCH --qos=regular
#SBATCH -o /local/storage/Projects/gonad-RNAseq/00_gonads/analysis/03_alignments/data/logs/%x_%j.out
#SBATCH -e /local/storage/Projects/gonad-RNAseq/00_gonads/analysis/03_alignments/data/logs/%x_%j.err

# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 01_makeStarIndex_V03.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Build one STAR index per morph reference (BlueX + morph MSY), using the
#   GTFs with UTRs in the exons. Run after 00_getRelevantFiles_V06.sh.
#
#   Usage: sbatch 01_makeStarIndex_V03.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

set -euo pipefail

export PATH=/programs/STAR-2.7.10b:$PATH

PROJECT=/local/storage/Projects/gonad-RNAseq/00_gonads
WORK=$PROJECT/analysis/03_alignments/data
GENOMES=$PROJECT/data/genomes/BlueX_MSY_refs

for m in Immac Parae Yellow Blue; do
  ref=BlueX_${m}MSY
  mkdir -p "$WORK/STARindex/$ref"
  # Trimmed reads are at most 119 bp (131 bp - 12 bp), so overhang = 118
  STAR --runMode genomeGenerate \
       --runThreadN "${SLURM_CPUS_PER_TASK:-32}" \
       --limitGenomeGenerateRAM 90000000000 \
       --genomeDir "$WORK/STARindex/$ref" \
       --genomeFastaFiles "$GENOMES/$ref/$ref.fa" \
       --sjdbGTFfile "$WORK/refs/$ref.utrExons.gtf" \
       --sjdbOverhang 118 \
       --outFileNamePrefix "$WORK/STARindex/$ref/"
done
