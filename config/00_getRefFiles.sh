#!/bin/bash
# DATE:   20261227
# AUTHOR: MZF
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#         Copy Reference genomes into the data/genomes folder
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%

DATA='/local/storage/Projects/gonad-RNAseq/00_gonads/data/genomes/'

cp -r /local/storage/Projects/Parae_Y_builds/FINAL_ASSEMBLIES/BlueX_MSY_refs/ $DATA