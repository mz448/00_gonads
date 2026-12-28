#!/bin/bash
#SBATCH --job-name=MakeStarIndexes
#SBATCH --mail-user=mz448@cornell.edu
#SBATCH --mail-type=ALL
#SBATCH --ntasks=36
#SBATCH --mem=100G
#SBATCH --partition=regular
#SBATCH --qos=regular
#SBATCH -o ./logs/%x_%j.out
#SBATCH -e ./logs/%x_%j.err
# NOTE: %x_%j is going to be the name of the job

# DATE:   20251208
# AUTHOR: MZF
# SCRIPT: 00_getRelevanFiles.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#         1) Make transcriptome indexes
#         2) Make indexes for STAR for all threee genomes
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# Genomes (base names)
PPIC_GENOME="P_picta_NCBIunmasked_fem"
PRET_GENOME="P_reticulata_BryantMat_fem"
PPAR_GENOME="P_parae_sandkam_fem"

# Check AGAT gff2gtf index functionality
# singularity run /programs/agat-1.2.0/agat.sif agat --tools

# Run the following command to make the transcriptome index

# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# POECILIA PICTA

# # Make gff2gtf
# singularity run --bind $PWD --pwd $PWD /programs/agat-1.2.0/agat.sif \
#   agat_convert_sp_gff2gtf.pl \
#   -gff ${PPIC_GENOME}.gff3 \
#   -o ${PPIC_GENOME}.gtf



# Filter Longest Isoforms
./filterLongestIsoformFromGTF_V01.sh \
  --gtf ${PPIC_GENOME}.gtf \
  --out ${PPIC_GENOME}.longest.gtf \
  --by cds \
  --prefix ${PPIC_GENOME}.longest
  
# Another method that requires Software installation:
# cgat gtf2gtf --method=filter --filter-method=longest-transcript 

# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# POECILIA RETICULATA
# # Make sure the Transcriptome is correctly formated with Tabs instead of spaces
# awk 'BEGIN{OFS="\t"} {$1=$1; print}' ${PRET_GENOME}.gff3 > ${PRET_GENOME}.tabs.gff3 
# rm ${PRET_GENOME}.gff3
# mv ${PRET_GENOME}.tabs.gff3 ${PRET_GENOME}.gff3
# 
# # Make gff2gtf
# singularity run --bind $PWD --pwd $PWD /programs/agat-1.2.0/agat.sif \
#   agat_convert_sp_gff2gtf.pl \
#   -gff ${PRET_GENOME}.gff3 \
#   -o ${PRET_GENOME}.gtf

# Filter Longest Isoforms
./filterLongestIsoformFromGTF_V01.sh \
  --gtf ${PRET_GENOME}.gtf \
  --out ${PRET_GENOME}.longest.gtf \
  --by cds \
  --prefix ${PRET_GENOME}

# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# POECILIA PARAE 

# # Make gff2gtf
# singularity run --bind $PWD --pwd $PWD /programs/agat-1.2.0/agat.sif \
#   agat_convert_sp_gff2gtf.pl \
#   -gff ${PPAR_GENOME}.gff3 \
#   -o ${PPAR_GENOME}.gtf
  
# Filter Longest Isoforms
./filterLongestIsoformFromGTF_V01.sh \
  --gtf ${PPAR_GENOME}.gtf \
  --out ${PPAR_GENOME}.longest.gtf \
  --by cds \
  --prefix ${PPAR_GENOME}

# gunzip ${PPIC_GENOME}.fa.gz

# STAR
export PATH=/programs/STAR-2.7.10b:$PATH

# run STAR to generate the index
STAR --runThreadN 12 --runMode genomeGenerate --genomeDir Pret_female_STARindex --genomeFastaFiles ${PRET_GENOME}.fa --sjdbGTFfile ${PRET_GENOME}.longest.gtf --sjdbOverhang 137
STAR --runThreadN 12 --runMode genomeGenerate --genomeDir Ppic_female_STARindex --genomeFastaFiles ${PPIC_GENOME}.fa --sjdbGTFfile ${PPIC_GENOME}.longest.gtf --sjdbOverhang 137
STAR --runThreadN 12 --runMode genomeGenerate --genomeDir Ppar_female_STARindex --genomeFastaFiles ${PPAR_GENOME}.fa --sjdbGTFfile ${PPAR_GENOME}.longest.gtf --sjdbOverhang 137

