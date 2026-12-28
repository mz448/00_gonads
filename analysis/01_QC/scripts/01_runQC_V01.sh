#!/bin/bash
# DATE: 20251212
# AUTHOR: MZF
# SCRIPT: 01_runQC_V01.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   run quality analysis per sample and in then compile using multiQC
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

# Add fastqc to the path
# not necessary

mkdir QC

# Run the analysis using FastQC, Decide the number of threads to use
fastqc /local/storage/Projects/gonad-RNAseq/01_QC/data/reads/*.fastq.gz -o /local/storage/Projects/gonad-RNAseq/01_QC/data/QC/ -t 100

# Sumarize all the results using multiQC
export PYTHONPATH=/programs/multiqc-1.15/lib64/python3.9/site-packages:/programs/multiqc-1.15/lib/python3.9/site-packages
export PATH=/programs/multiqc-1.15/bin:$PATH

mkdir  multiQC

# Run multiqc
multiqc /local/storage/Projects/gonad-RNAseq/01_QC/data/QC -o /local/storage/Projects/gonad-RNAseq/01_QC/data/multiQC