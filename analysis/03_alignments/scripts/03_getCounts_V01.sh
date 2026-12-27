#!/bin/bash
# DATE: 20251208
# AUTHOR: MZF
# SCRIPT: 03_getCounts_V01.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Get counts from STAR alignments
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%


# combine mapping from counts tables
cd Pret_mapping_STAR/
cp /local/storage/Projects/gonad-RNAseq/00_PreliminaryAnalysis_3prime-RNAseq/STAR/gonad_mapping_STAR/CombineExpression.pl .
cp /local/storage/Projects/gonad-RNAseq/00_PreliminaryAnalysis_3prime-RNAseq/STAR/gonad_mapping_STAR/counts.sh .
./counts.sh
./CombineExpression.pl counts/*fastq > Pret_combined_Counts.tab
# check the mapping quality
ls | grep pret | grep final.out | cat | sed "s/.*Gonad/Gonad/" > pret.list &&
grep "Uniquely mapped reads %" $(cat pret.list) > pret.mappingPercentages.txt
cd ..

# combine mapping from counts tables
cd Ppic_mapping_STAR/
cp /local/storage/Projects/gonad-RNAseq/00_PreliminaryAnalysis_3prime-RNAseq/STAR/gonad_mapping_STAR/CombineExpression.pl .
cp /local/storage/Projects/gonad-RNAseq/00_PreliminaryAnalysis_3prime-RNAseq/STAR/gonad_mapping_STAR/counts.sh .
./counts.sh
./CombineExpression.pl counts/*fastq > Ppic_combined_Counts.tab
# check the mapping quality
ls | grep ppic | grep final.out | cat | sed "s/.*Gonad/Gonad/" > ppic.list &&
grep "Uniquely mapped reads %" $(cat ppic.list) > ppic.mappingPercentages.txt
cd ..

# combine mapping from counts tables
cd Ppar_mapping_STAR/
cp /local/storage/Projects/gonad-RNAseq/00_PreliminaryAnalysis_3prime-RNAseq/STAR/gonad_mapping_STAR/CombineExpression.pl .
cp /local/storage/Projects/gonad-RNAseq/00_PreliminaryAnalysis_3prime-RNAseq/STAR/gonad_mapping_STAR/counts.sh .
./counts.sh
./CombineExpression.pl counts/*fastq > Ppar_combined_Counts.tab
# check the mapping quality
ls | grep ppar | grep final.out | cat | sed "s/.*Gonad/Gonad/" > ppar.list
grep "Uniquely mapped reads %" $(cat ppar.list) > ppar.mappingPercentages.txt
cd ..


