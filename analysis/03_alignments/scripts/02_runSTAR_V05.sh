#!/bin/bash -l
#SBATCH --job-name=RunSTAR
#SBATCH --mail-user=mz448@cornell.edu
#SBATCH --mail-type=ALL
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=200G
#SBATCH --partition=regular
#SBATCH --qos=regular
#SBATCH -o /local/storage/Projects/gonad-RNAseq/00_gonads/analysis/03_alignments/data/logs/%x_%j.out
#SBATCH -e /local/storage/Projects/gonad-RNAseq/00_gonads/analysis/03_alignments/data/logs/%x_%j.err

# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 02_runSTAR_V05.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Align each P. parae male to its own morph's reference and count reads
#   per gene. Alignment filters are those of make_STAR_commands_3-prime.sh
#   (preliminary analysis). Run after 01_makeStarIndex (V03 or V04).
#   Runs 8 samples at a time with 10 threads each, largest files first.
#
#   Usage: sbatch 02_runSTAR_V05.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

set -euo pipefail

export PATH=/programs/STAR-2.7.10b:$PATH

PROJECT=/local/storage/Projects/gonad-RNAseq/00_gonads
export WORK=$PROJECT/analysis/03_alignments/data
TABLE=$WORK/samples_males.tsv
export THREADS=10
JOBS=8
# parallel must use bash to see the exported align function
export PARALLEL_SHELL=/bin/bash

align() {
  local sample=$1 ref=$2 fastq=$3
  local out=$WORK/STAR/$ref
  mkdir -p "$out"
  STAR --genomeDir "$WORK/STARindex/$ref" \
       --readFilesCommand zcat \
       --readFilesIn "$fastq" \
       --runThreadN "$THREADS" \
       --quantMode GeneCounts \
       --sjdbGTFfeatureExon exon \
       --sjdbGTFtagExonParentGene gene_id \
       --outFilterScoreMinOverLread 0 \
       --outFilterMatchNminOverLread 0.33 \
       --outFilterMismatchNoverLmax 0.33 \
       --alignSJoverhangMin 8 \
       --alignSJDBoverhangMin 1 \
       --alignIntronMin 20 \
       --alignIntronMax 100000 \
       --outFilterType BySJout \
       --outFilterMultimapScoreRange 0 \
       --outFilterMultimapNmax 1 \
       --outSAMattributes NH HI NM MD \
       --outSAMtype BAM Unsorted \
       --outFileNamePrefix "$out/$sample."
}
export -f align

# Table columns: sample, morph, ref, fastq
# Largest FASTQ first, so a big sample does not run alone at the end
tail -n +2 "$TABLE" |
  while IFS=$'\t' read -r sample morph ref fastq; do
    printf '%s\t%s\t%s\t%s\t%s\n' "$(stat -L -c %s "$fastq")" "$sample" "$morph" "$ref" "$fastq"
  done |
  sort -k1,1nr | cut -f2- |
  parallel -j "$JOBS" --colsep '\t' --halt soon,fail=1 \
           --joblog "$WORK/logs/star_parallel.joblog" align {1} {3} {4}
