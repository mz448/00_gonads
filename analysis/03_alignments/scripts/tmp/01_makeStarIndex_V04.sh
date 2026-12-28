#!/bin/bash -l
#SBATCH --job-name=MakeStarIndexes
#SBATCH --mail-user=mz448@cornell.edu
#SBATCH --mail-type=ALL
#SBATCH --array=0-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --partition=regular
#SBATCH --qos=regular
#SBATCH -o /local/storage/Projects/gonad-RNAseq/00_gonads/analysis/03_alignments/data/logs/%x_%A_%a.out
#SBATCH -e /local/storage/Projects/gonad-RNAseq/00_gonads/analysis/03_alignments/data/logs/%x_%A_%a.err

# NOT TESTED: V04 parallellize the 4 genomes

# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 01_makeStarIndex_V04.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Build one STAR index per morph reference (BlueX + morph MSY), using the
#   GTFs with UTRs in the exons. The four indexes are built in parallel as a
#   Slurm job array (one task per morph). Run after 00_getRelevantFiles_V06.sh
#   and wait for all four tasks before 02_runSTAR_V04.sh.
#
#   Usage: sbatch 01_makeStarIndex_V04.sh
#   Rerun one morph only (0=Immac 1=Parae 2=Yellow 3=Blue):
#          sbatch --array=2 01_makeStarIndex_V04.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%


set -euo pipefail

export PATH=/programs/STAR-2.7.10b:$PATH

PROJECT=/local/storage/Projects/gonad-RNAseq/00_gonads
WORK=$PROJECT/analysis/03_alignments/data
GENOMES=$PROJECT/data/genomes/BlueX_MSY_refs

MORPHS=(Immac Parae Yellow Blue)
ref=BlueX_${MORPHS[$SLURM_ARRAY_TASK_ID]}MSY

echo "Task $SLURM_ARRAY_TASK_ID: indexing $ref"
mkdir -p "$WORK/STARindex/$ref"
# Trimmed reads are at most 119 bp (131 bp - 12 bp), so overhang = 118
STAR --runMode genomeGenerate \
     --runThreadN "${SLURM_CPUS_PER_TASK:-16}" \
     --limitGenomeGenerateRAM 60000000000 \
     --genomeDir "$WORK/STARindex/$ref" \
     --genomeFastaFiles "$GENOMES/$ref/$ref.fa" \
     --sjdbGTFfile "$WORK/refs/$ref.utrExons.gtf" \
     --sjdbOverhang 118 \
     --outFileNamePrefix "$WORK/STARindex/$ref/"
