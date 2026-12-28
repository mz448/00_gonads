#!/usr/bin/env bash
# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 00_getRelevantFiles_V06.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Prepare inputs for the P. parae male morph comparison (run on the server):
#   1) Write the sample table (15 males; ppar_b_3 excluded, too few reads)
#   2) Link the trimmed reads by morph
#   3) Write GTFs with the UTRs merged into the exons (all isoforms kept)
#
#   Usage: bash 00_getRelevantFiles_V06.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
set -euo pipefail

PROJECT=/local/storage/Projects/gonad-RNAseq/00_gonads
WORK=$PROJECT/analysis/03_alignments/data
READS=$PROJECT/analysis/02_trimming/data/trimmed/reads
SHEET=$PROJECT/data/samples/3prRNAseq_samples.txt
GENOMES=$PROJECT/data/genomes/BlueX_MSY_refs

mkdir -p "$WORK"/{reads,refs,logs,tmp}
TABLE=$WORK/samples_males.tsv

# Columns of the sample sheet: 1 file, 6 species, 7 morph, 9 sex (CRLF line ends)
printf 'sample\tmorph\tref\tfastq\n' > "$TABLE"
tr -d '\r' < "$SHEET" | awk -F'\t' -v OFS='\t' -v reads="$WORK/reads" '
  BEGIN { ref["immaculata"]="Immac"; ref["parae"]="Parae"; ref["yellow"]="Yellow"; ref["blue"]="Blue" }
  NR > 1 && $6 == "ppar" && $9 == "male" {
    if (!match($1, /ppar_[a-z]_[0-9]+/)) { print "Bad file name: " $1 > "/dev/stderr"; exit 1 }
    s = substr($1, RSTART, RLENGTH)
    if (s == "ppar_b_3") next
    if (!($7 in ref)) { print "Unknown morph: " $7 > "/dev/stderr"; exit 1 }
    r = "BlueX_" ref[$7] "MSY"
    print s, $7, r, reads "/" r "/" $1
  }' | sort >> "$TABLE"

n=$(( $(wc -l < "$TABLE") - 1 ))
[[ $n -eq 15 ]] || { echo "Expected 15 males, found $n" >&2; exit 1; }

tail -n +2 "$TABLE" | while IFS=$'\t' read -r sample morph ref fastq; do
  src=$READS/$(basename "$fastq")
  [[ -s $src ]] || { echo "Missing trimmed reads: $src" >&2; exit 1; }
  mkdir -p "$(dirname "$fastq")"
  ln -sfn "$src" "$fastq"
done

for m in Immac Parae Yellow Blue; do
  ref=BlueX_${m}MSY
  echo "Merging UTRs into exons: $ref"
  python3 - "$GENOMES/$ref/$ref.braker_utr.gtf" > "$WORK/refs/$ref.utrExons.gtf" <<'PY'
import re, sys
from collections import defaultdict

PARTS = {"CDS", "exon", "five_prime_UTR", "three_prime_UTR"}
intervals, cds, info = defaultdict(list), defaultdict(list), {}

with open(sys.argv[1]) as gtf:
    for line in gtf:
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in PARTS:
            continue
        gene = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        tx = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        intervals[tx].append((int(f[3]), int(f[4])))
        if f[2] == "CDS":
            cds[tx].append((f[3], f[4], f[7]))
        info[tx] = (gene, f[0], f[1], f[6])

for tx, (gene, chrom, source, strand) in info.items():
    merged = []
    for start, end in sorted(intervals[tx]):
        if merged and start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    attr = f'transcript_id "{tx}"; gene_id "{gene}";'
    def out(feature, start, end, phase="."):
        print(chrom, source, feature, start, end, ".", strand, phase, attr, sep="\t")
    out("transcript", merged[0][0], merged[-1][1])
    for start, end in merged:
        out("exon", start, end)
    for start, end, phase in cds[tx]:
        out("CDS", start, end, phase)

exon_tx = len(info)
print(f"  transcripts: {exon_tx}; genes: {len({v[0] for v in info.values()})}", file=sys.stderr)
PY
done

echo "Done. Sample table: $TABLE"
