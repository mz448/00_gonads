#!/usr/bin/env bash
# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 03_getCounts_V02.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Combine STAR gene counts (run on the server, after 02_runSTAR_V04.sh):
#   - shared_counts.tsv   : genes common to all four references (not MSY)
#   - MSY_<morph>.tsv     : counts and CPM of each morph's MSY genes
#   - mapping_qc.tsv      : mapping and assignment summary, strand check
#   Uses the forward-stranded column, as the preliminary counts.sh did, and
#   stops if a sample does not look forward stranded.
#
#   Usage: bash 03_getCounts_V02.sh
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
set -euo pipefail

PROJECT=/local/storage/Projects/gonad-RNAseq/00_gonads

python3 - "$PROJECT" <<'PY'
import os, re, sys

project = sys.argv[1]
work = f"{project}/analysis/03_alignments/data"
genomes = f"{project}/data/genomes/BlueX_MSY_refs"
outdir = f"{work}/counts"
os.makedirs(outdir, exist_ok=True)

def rows(path):
    with open(path) as handle:
        return [line.rstrip("\r\n").split("\t") for line in handle if line.strip()]

samples = rows(f"{work}/samples_males.tsv")[1:]   # sample, morph, ref, fastq
msy, shared, msy_counts, qc = {}, {}, {}, []

for sample, morph, ref, _ in samples:
    if ref not in msy:
        msy[ref] = [r[0] for r in rows(f"{genomes}/{ref}/{ref}.MSY_genes.tsv")[1:]]
    prefix = f"{work}/STAR/{ref}/{sample}."
    table = rows(prefix + "ReadsPerGene.out.tab")
    summary = {r[0]: int(r[2]) for r in table[:4]}       # N_* lines
    genes = {r[0]: int(r[2]) for r in table[4:]}         # column 3 = forward
    fwd = sum(genes.values())
    rev = sum(int(r[3]) for r in table[4:])
    if fwd == 0 or fwd / (fwd + rev) < 0.8:
        sys.exit(f"{sample}: forward fraction too low (fwd={fwd}, rev={rev}); check strandedness")

    with open(prefix + "Log.final.out") as handle:
        log = handle.read()
    def stat(name):
        return re.search(re.escape(name) + r" \|\s+(\S+)", log).group(1)

    missing = [g for g in msy[ref] if g not in genes]
    if missing:
        sys.exit(f"{sample}: MSY genes absent from counts: {missing}")
    shared[sample] = {g: n for g, n in genes.items() if g not in set(msy[ref])}
    msy_counts.setdefault(morph, {})[sample] = (
        ref, {g: (genes[g], 1e6 * genes[g] / fwd) for g in msy[ref]})
    qc.append([sample, morph, stat("Number of input reads"), stat("Uniquely mapped reads %"),
               summary["N_noFeature"], summary["N_ambiguous"], fwd, f"{fwd / (fwd + rev):.3f}"])

order = [s[0] for s in samples]
gene_ids = list(shared[order[0]])
for s in order:
    if set(shared[s]) != set(gene_ids):
        sys.exit(f"{s}: shared gene set differs between references")

def write(path, header, body):
    with open(path, "w") as out:
        for r in [header] + body:
            out.write("\t".join(map(str, r)) + "\n")

write(f"{outdir}/shared_counts.tsv", ["gene_id"] + order,
      [[g] + [shared[s][g] for s in order] for g in gene_ids])
for morph, data in msy_counts.items():
    names = list(data)
    ref = data[names[0]][0]
    write(f"{outdir}/MSY_{morph}.tsv",
          ["gene_id"] + [f"{s}_count" for s in names] + [f"{s}_CPM" for s in names],
          [[g] + [data[s][1][g][0] for s in names] + [f"{data[s][1][g][1]:.2f}" for s in names]
           for g in msy[ref]])
write(f"{outdir}/mapping_qc.tsv",
      ["sample", "morph", "input_reads", "uniquely_mapped_pct", "no_feature",
       "ambiguous", "assigned_shared_and_MSY", "forward_fraction"], qc)
print(f"{len(order)} samples, {len(gene_ids)} shared genes -> {outdir}")
PY
