#!/usr/bin/env bash
# DATE: 2025-12-08
# AUTHOR: MZF
# SCRIPT: 00_getRelevantFiles_V04.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Get genomes and transcriptomes from:
#   - P. reticulata (Meridia's assembly) - Female Genome
#   - P. picta (NCBI with updated 3'Prime UTRs) - Female Genome
#   - P. parae (Ben's assembly and Ehren's annotations) - Female Genome
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

set -euo pipefail

echo "Genomes retrieved on $(date)"

# Genomes (base names)
PPIC_GENOME="P_picta_NCBIunmasked_fem"
PRET_GENOME="P_reticulata_BryantMat_fem"
PPAR_GENOME="P_parae_sandkam_fem"

# P. picta
echo "P. picta genome:
  FASTA (From NCBI)                 : ${PPIC_GENOME}.fa.gz
  GFF  (Updated 3'Prime annotations): Ppicta_PASA_Updates.gff3 -> ${PPIC_GENOME}.gff3"
cp /local/storage/Useful_Genomes/Poecilia_picta/Ensemble_Nov13_2025/unmasked.fa.gz "${PPIC_GENOME}.fa.gz"
# run following line from Ehren's server
# scp Ppicta_PASA_Updates.gff3 mz448@cbsusandkam.biohpc.cornell.edu:/local/storage/Projects/gonad-RNAseq/03_alignments/data/Ppicta_PASA_Updates.gff3
mv Ppicta_PASA_Updates.gff3 "${PPIC_GENOME}.gff3"

# P. reticulata (Meridia's assembly) - Female Genome
echo "P. reticulata genome:
  FASTA (From Meridia's Maternal assembly): ${PRET_GENOME}.fa
  GFF  (From Meridia's Maternal assembly) : pasa_maternal_oriented_named.gff3 -> ${PRET_GENOME}.gff3
  Retrieved on $(date)"
cp /local/storage/Projects/p_reticulata_assembly/0_exploration/5_correct_annotation_orientation/2_reorient/oriented/mat_masked_oriented.fa "${PRET_GENOME}.fa"
cp /local/storage/Projects/p_reticulata_assembly/5_annotation/4_functional/2_blast2go/old/pasa_maternal_oriented_named.gff3 "${PRET_GENOME}.gff3"

# P. parae
echo "P. parae genome:
  FASTA (From Ben's assembly)    : ${PPAR_GENOME}.fa
  GFF  (From Ehren's annotations): P_parae_Female.gff3 -> ${PPAR_GENOME}.gff3
  Retrieved on $(date)"
cp /local/storage/Useful_Genomes/Poecilia_parae/P_parae_Female.fa "${PPAR_GENOME}.fa"
cp /local/storage/Useful_Genomes/Poecilia_parae/P_parae_Female.gff3 "${PPAR_GENOME}.gff3"
cp /local/storage/Useful_Genomes/Poecilia_parae/P_parae_Female.gtf "${PPAR_GENOME}.gtf"

# Reads
READS="/local/storage/Projects/gonad-RNAseq/00_PreliminaryAnalysis_3prime-RNAseq/bbduk/bbduk_clean/reads"

for SPECIES in ppar ppic pret; do
  mkdir -p "reads_${SPECIES}"
  ln -sf "${READS}"/*"${SPECIES}"* "reads_${SPECIES}/"
done
