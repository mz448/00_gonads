#!/bin/bash
# DATE: 20251208
# AUTHOR: MZF
# SCRIPT: 00_getRelevanFiles.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Get genomes and trasncriptomes from:
#   - P. reticulata (Meridia's assembly) - Female Genome
#   - P. picta (NCBI with updated 3'Prime UTRs) - Female Genome
#   - P. parae (Ben's assembly and Ehrens annotations) - Female Genome
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

echo "Genomes retrieved on $(date)"

#Genomes
PPIC_GENOME="P_picta_NCBIunmasked_fem"
PRET_GENOME="P_reticulata_BryantMat_fem"
PPAR_GENOME="P_parae_sandkam_fem"


# P. Picta
    # copy the Picta Genome
    echo "P. picta genome: \
          FASTA (From NCBI)                : $PPIC_GENOME.fa.gz \
          GFF (Updated 3'Prime annotations): Ppicta_PASA_Updates.gff3 → $PPIC_GENOME.gff3"
    cp /local/storage/Useful_Genomes/Poecilia_picta/Ensemble_Nov13_2025/unmasked.fa.gz $PPIC_GENOME.fa.gz
    # run following line from ehrens server
    #scp Picta_PASA_Updates.gff3 mz448@cbsusandkam.biohpc.cornell.edu:/local/storage/Projects/gonad-RNAseq/03_alignments/data/Ppicta_PASA_Updates.gff3
    mv Ppicta_PASA_Updates.gff3 $PPIC_GENOME.gff3
    
    
# P. reticulata 
    # copy from useful genomes
    # cp /local/storage/Useful_Genomes/Poecilia_reticulata/GCF_000633615.1_Guppy_female_1.0_MT_genomic.fna . 
    # cp /local/storage/Useful_Genomes/Poecilia_reticulata/GCF_000633615.1_Guppy_female_1.0_MT_genomic.gff .
    # cp /local/storage/Useful_Genomes/Poecilia_reticulata/GCF_000633615.1_Guppy_female_1.0_MT_genomic.gtf .
    
    # -OR-
    # Get the NCIB pret Genome from the web 
    # export PATH=/programs/ncbi_datasets:$PATH
    # datasets download genome accession GCF_000633615.1 \
    #   --include genome,rna,gff3,gtf \
    #   --filename GCF_000633615.1_ncbi_dataset.zip
    
    # -OR-
    # (Meridia's assembly) - Female Genome
    # Assemblies
    # Male - 
    # /local/storage/Projects/p_reticulata_assembly/0_exploration/5_correct_annotation_orientation/2_reorient/oriented/pat_masked_oriented.fa
    # Female - 
echo "P. reticulata genome: \
        FASTA (From Meridia's Maternal assembly)  : $PRET_GENOME.fa \
        GFF (From Meridia's Maternal assembly)    : pasa_maternal_oriented_named.gff3 → $PRET_GENOME.gff3 \
        Retrieved on $(date)"
    cp /local/storage/Projects/p_reticulata_assembly/0_exploration/5_correct_annotation_orientation/2_reorient/oriented/mat_masked_oriented.fa $PRET_GENOME.fa
    
    # Annotations:
    # Male - 
    # /local/storage/Projects/p_reticulata_assembly/5_annotation/4_functional/2_blast2go/old/pasa_paternal_oriented_named.gff3
    # Female -  
    cp /local/storage/Projects/p_reticulata_assembly/5_annotation/4_functional/2_blast2go/old/pasa_maternal_oriented_named.gff3 $PRET_GENOME.gff3


# P. parae
echo "P. Parae genome: \
        FASTA (From Ben's assembly)       : $PPAR_GENOME.fa \
        GFF (From Ehren's Annotations)    : P_parae_Female.gff3 → $PPAR_GENOME.gff3 \
        Retrieved on $(date)"
    # Copy Parae
    cp /local/storage/Useful_Genomes/Poecilia_parae/P_parae_Female.fa $PPAR_GENOME.fa
    cp /local/storage/Useful_Genomes/Poecilia_parae/P_parae_Female.gff3 $PPAR_GENOME.gff3
    cp /local/storage/Useful_Genomes/Poecilia_parae/P_parae_Female.gtf $PPAR_GENOME.gft
    
    
    # Get reads: 
    READS='/local/storage/Projects/gonad-RNAseq/00_PreliminaryAnalysis_3prime-RNAseq/bbduk/bbduk_clean/reads'
    
    for SPECIES in ppar ppic pret; do
        # make a folder per species (if it doesn't exist yet)
        mkdir -p "reads_${SPECIES}"
        # create symlinks for all files that contain that species tag
        ln -s "$READS"/*"${SPECIES}"* "reads_${SPECIES}/"
    done