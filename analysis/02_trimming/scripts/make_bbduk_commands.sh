#! /usr/bin/bash

# Usage: run_bbduk.sh [Raw_data directory] [Threads]

# Run this command specifying the directory containing all of your raw sample.fastq files
# This will run bbduk on all .fastq files and save the processed output to
# Make sure to move the unknown.fastq or whatever it is called (no assigned sample), as this will be a large, useless file to process

# Check if bbduk_commands.list exists before removing
if [ -e bbduk_commands.list ]; then
    rm bbduk_commands.list
fi

# Check if bbduk_clean directory exists before removing
if [ -d bbduk_clean ]; then
    rm -rf bbduk_clean
fi

# Create bbduk_clean directory
mkdir bbduk_clean

# Create new commands.list file using the following settings:
for i in $1/*.fastq.gz
	do
		echo 'bbduk.sh in='$i 'out=./bbduk_clean/'$i' ref=Ill_Truseq_adapters.fasta threads=1 forcetrimleft=12 ktrim=r k=13 mink=5 qtrim=rl trimq=10 minlen=50 trimpolya=5 trimpolyg=5 > /dev/null 2>&1' >> bbduk_commands.list
	done

# Run commands
# Comment this out until you know your commands look right, uncomment the next line to run bbduk
# parallel -j $2 < commands.list
