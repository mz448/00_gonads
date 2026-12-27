#!/bin/bash
# DATE: 20251212
# AUTHOR: MZF
# SCRIPT: 00_getRelevanFiles.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Link samples
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

mkdir -p reads
cd reads || exit 1

for READ in /local/storage/Sequencing_Reads/RNA/Gonads/*.fastq.gz; do
  ln -s -- "$READ" .
done