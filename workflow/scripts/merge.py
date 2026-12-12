"""Merge per-sample results of one mapping method into gene x sample TPM and count tables.

star_rsem   : RSEM genes.results (already per gene)
star_counts : STAR ReadsPerGene.out.tab (unstranded column); TPM computed with exon-union gene lengths
kallisto    : abundance.tsv (per transcript) summed to genes
Standard library only, so it needs no extra packages.
"""
import argparse
import csv
import re

p = argparse.ArgumentParser()
p.add_argument("--method", required=True, choices=["star_rsem", "star_counts", "kallisto"])
p.add_argument("--gtf", required=True)
p.add_argument("--tpm", required=True)
p.add_argument("--counts", required=True)
p.add_argument("--samples", nargs="+", required=True)
p.add_argument("--files", nargs="+", required=True)
a = p.parse_args()
assert len(a.samples) == len(a.files), "need one file per sample"
for s, f in zip(a.samples, a.files):
    assert s in f, "sample %s and file %s do not match" % (s, f)


def read_gtf(path):
    """transcript -> gene, and the exons of every gene."""
    tx2gene, exons = {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if f[2] != "exon":
                continue
            gene = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            tx = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            tx2gene[tx] = gene
            exons.setdefault(gene, []).append((int(f[3]), int(f[4])))
    return tx2gene, exons


def union_length(intervals):
    total, end = 0, 0
    for s, e in sorted(intervals):
        if e > end:
            total += e - max(s - 1, end)
            end = e
    return total


tx2gene, exons = read_gtf(a.gtf)
genes = sorted(exons)
length = {g: union_length(v) for g, v in exons.items()}
reads_total = {}
tpm, counts = {}, {}

for sample, path in zip(a.samples, a.files):
    t = dict.fromkeys(genes, 0.0)
    c = dict.fromkeys(genes, 0.0)
    with open(path) as fh:
        if a.method == "star_rsem":
            for r in csv.DictReader(fh, delimiter="\t"):
                t[r["gene_id"]] = float(r["TPM"])
                c[r["gene_id"]] = float(r["expected_count"])
        elif a.method == "kallisto":
            for r in csv.DictReader(fh, delimiter="\t"):
                g = tx2gene[r["target_id"].split("|")[0]]
                t[g] += float(r["tpm"])
                c[g] += float(r["est_counts"])
        else:
            total = 0
            for line in fh:
                f = line.rstrip("\n").split("\t")
                total += int(f[1])
                if not f[0].startswith("N_"):
                    c[f[0]] = int(f[1])
            reads_total[sample] = total
            rate = {g: c[g] / length[g] for g in genes}
            s = sum(rate.values())
            assert s > 0, "no counted reads in " + path
            t = {g: rate[g] / s * 1e6 for g in genes}
    tpm[sample], counts[sample] = t, c


def write(path, table):
    with open(path, "w") as out:
        out.write("gene_id\t" + "\t".join(a.samples) + "\n")
        for g in genes:
            out.write(g + "\t" + "\t".join("%.10g" % table[s][g] for s in a.samples) + "\n")


write(a.tpm, tpm)
write(a.counts, counts)
if reads_total:  # number of input reads per sample, used for "share of reads assigned"
    with open(a.counts.replace("star_counts_counts.tsv", "reads_total.tsv"), "w") as out:
        out.write("sample\treads\n")
        for s in a.samples:
            out.write("%s\t%d\n" % (s, reads_total[s]))
print("%s: %d genes x %d samples" % (a.method, len(genes), len(a.samples)))
