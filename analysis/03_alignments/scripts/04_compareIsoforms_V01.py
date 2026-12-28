#!/usr/bin/env python3
# DATE: 20261227
# AUTHOR: MZF
# SCRIPT: 04_compareIsoforms_V01.py
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
# GOAL:
#   Compare gene models for counting, without remapping:
#     all     : all isoforms (current pipeline)
#     cds     : one isoform per gene, longest coding sequence
#     total   : one isoform per gene, longest CDS + UTRs
#     utr3    : one isoform per gene, longest 3' UTR (ties: longest CDS)
#   1) Annotation metrics on BlueX_ParaeMSY
#   2) Read assignment on a 10% sample of each male's BAM (same strand,
#      unique reads, a simplified version of STAR GeneCounts)
#   Run after 02_runSTAR. Writes two tables to data/isoform_comparison/.
#
#   Usage (on the server): python3 04_compareIsoforms_V01.py
# ~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%~~~~~%
import os
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from multiprocessing import Pool

PROJECT = "/local/storage/Projects/gonad-RNAseq/00_gonads"
WORK = f"{PROJECT}/analysis/03_alignments/data"
GENOMES = f"{PROJECT}/data/genomes/BlueX_MSY_refs"
OUT = f"{WORK}/isoform_comparison"
SAMTOOLS = shutil.which("samtools") or "/programs/samtools-1.20/bin/samtools"
MODELS = ["all", "cds", "total", "utr3"]
PARTS = {"CDS", "exon", "five_prime_UTR", "three_prime_UTR"}
BIN = 5000


def union(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def size(intervals):
    return sum(end - start + 1 for start, end in union(intervals))


def load_models(ref):
    """Return {model: {gene: (chrom, strand, exon intervals)}} and the choices."""
    exons, cds, utr3 = defaultdict(list), defaultdict(list), defaultdict(list)
    info = {}
    with open(f"{GENOMES}/{ref}/{ref}.braker_utr.gtf") as gtf:
        for line in gtf:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in PARTS:
                continue
            gene = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            tx = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            start, end = int(f[3]), int(f[4])
            exons[tx].append((start, end))
            if f[2] == "CDS":
                cds[tx].append((start, end))
            elif f[2] == "three_prime_UTR":
                utr3[tx].append((start, end))
            info[tx] = (gene, f[0], f[6])
    genes = defaultdict(list)
    for tx, (gene, _, _) in info.items():
        genes[gene].append(tx)
    rank = {
        "cds": lambda t: (size(cds[t]), t),
        "total": lambda t: (size(exons[t]), size(cds[t]), t),
        "utr3": lambda t: (size(utr3[t]), size(cds[t]), t),
    }
    models, chosen = {m: {} for m in MODELS}, {m: {} for m in rank}
    for gene, txs in genes.items():
        _, chrom, strand = info[txs[0]]
        models["all"][gene] = (chrom, strand, union([x for t in txs for x in exons[t]]))
        for m, key in rank.items():
            best = max(txs, key=key)
            chosen[m][gene] = best
            models[m][gene] = (chrom, strand, union(exons[best]))
    return models, chosen, genes


def overlap_between_genes(model):
    by_strand = defaultdict(list)
    for gene, (chrom, strand, ivs) in model.items():
        by_strand[chrom, strand] += [(s, e, gene) for s, e in ivs]
    bases, involved = 0, set()
    for ivs in by_strand.values():
        reach, owner = 0, None
        for start, end, gene in sorted(ivs):
            if start <= reach and gene != owner:
                bases += min(end, reach) - start + 1
                involved |= {gene, owner}
            if end > reach:
                reach, owner = end, gene
    return bases, len(involved)


def annotation_table():
    models, chosen, genes = load_models("BlueX_ParaeMSY")
    multi = [g for g in genes if len(genes[g]) > 1]
    rows = []
    for m in MODELS:
        lost = []
        for gene in multi:
            _, strand, full = models["all"][gene]
            kept = models[m][gene][2]
            d = kept[0][0] - full[0][0] if strand == "-" else full[-1][1] - kept[-1][1]
            if d > 100:
                lost.append(d)
        lost.sort()
        bases, n_genes = overlap_between_genes(models[m])
        exonic = sum(size(v[2]) for v in models[m].values())
        differs = sum(chosen[m][g] != chosen["cds"][g] for g in multi) if m != "all" else "NA"
        rows.append([m, f"{exonic / 1e6:.2f}", len(lost), lost[len(lost) // 2] if lost else 0,
                     round(bases / 1000), n_genes, differs])
    header = ["model", "exonic_Mb", "genes_3prime_end_cut_gt100bp", "median_cut_bp",
              "same_strand_overlap_kb", "genes_in_overlap", "genes_choosing_other_isoform_than_cds"]
    return header, rows, len(genes), len(multi)


def index(model):
    bins = defaultdict(list)
    for gene, (chrom, strand, ivs) in model.items():
        for start, end in ivs:
            for b in range(start // BIN, end // BIN + 1):
                bins[chrom, strand, b].append((start, end, gene))
    return bins


def assign(bins, chrom, strand, blocks):
    hits = set()
    for start, end in blocks:
        for b in range(start // BIN, end // BIN + 1):
            for s, e, gene in bins.get((chrom, strand, b), ()):
                if s <= end and e >= start:
                    hits.add(gene)
    if not hits:
        return "none"
    return "assigned" if len(hits) == 1 else "ambiguous"


def count_sample(row):
    sample, morph, ref = row[:3]
    models = load_models(ref)[0]
    idx = {m: index(models[m]) for m in MODELS}
    n, total = Counter(), 0
    bam = f"{WORK}/STAR/{ref}/{sample}.Aligned.out.bam"
    proc = subprocess.Popen([SAMTOOLS, "view", "-F", "0x904", "-s", "42.1", bam],
                            stdout=subprocess.PIPE, text=True)
    for line in proc.stdout:
        f = line.split("\t", 6)
        pos, blocks = int(f[3]), []
        for length, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
            length = int(length)
            if op in "M=XD":
                blocks.append((pos, pos + length - 1))
                pos += length
            elif op == "N":
                pos += length
        strand = "-" if int(f[1]) & 16 else "+"
        total += 1
        for m in MODELS:
            n[m, assign(idx[m], f[2], strand, blocks)] += 1
    if proc.wait():
        raise RuntimeError(f"samtools failed for {sample}")
    return sample, morph, total, n


def write(path, header, rows):
    with open(path, "w") as out:
        for r in [header] + rows:
            out.write("\t".join(map(str, r)) + "\n")
    print(f"== {path}")
    with open(path) as handle:
        print(handle.read())


def main():
    os.makedirs(OUT, exist_ok=True)
    header, rows, n_genes, n_multi = annotation_table()
    print(f"genes={n_genes} genes_with_several_isoforms={n_multi}")
    write(f"{OUT}/annotation.tsv", header, rows)

    with open(f"{WORK}/samples_males.tsv") as handle:
        samples = [line.rstrip("\n").split("\t") for line in handle][1:]
    with Pool(8) as pool:
        results = pool.map(count_sample, samples)

    groups = defaultdict(lambda: [0, Counter()])
    body = []
    for sample, morph, total, n in results:
        for name in (morph, "all_males"):
            groups[name][0] += total
            groups[name][1].update(n)
        body += [[sample, total, m] + [f"{100 * n[m, k] / total:.2f}"
                 for k in ("assigned", "none", "ambiguous")] for m in MODELS]
    for name, (total, n) in groups.items():
        body += [[name, total, m] + [f"{100 * n[m, k] / total:.2f}"
                 for k in ("assigned", "none", "ambiguous")] for m in MODELS]
    write(f"{OUT}/assignment.tsv",
          ["sample_or_group", "reads_sampled", "model", "assigned_pct", "no_gene_pct",
           "ambiguous_pct"], body)


if __name__ == "__main__":
    main()
