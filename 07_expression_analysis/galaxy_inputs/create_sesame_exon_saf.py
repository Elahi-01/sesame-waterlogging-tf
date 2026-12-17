#!/usr/bin/env python3
import os
from collections import defaultdict

gff = "00_genome/sesame_annotation.gff"
out = "08_expression_analysis/galaxy_inputs/sesame_exon_featureCounts.saf"

def parse_attr(s):
    d = {}
    for item in s.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
    return d

gene_name = {}
rna_to_gene = {}

with open(gff, encoding="utf-8") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        feature = p[2]
        attr = parse_attr(p[8])

        if feature == "gene":
            gid = attr.get("ID", "")
            name = attr.get("Name", attr.get("gene", gid.replace("gene-", "")))
            if gid:
                gene_name[gid] = name

with open(gff, encoding="utf-8") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        feature = p[2]
        attr = parse_attr(p[8])

        if feature in ["mRNA", "transcript"]:
            rid = attr.get("ID", "")
            parent = attr.get("Parent", "")
            gname = gene_name.get(parent, parent.replace("gene-", ""))
            if rid:
                rna_to_gene[rid] = gname

rows = set()

with open(gff, encoding="utf-8") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue

        chrom, source, feature, start, end, score, strand, phase, attr = p
        if feature != "exon":
            continue

        a = parse_attr(attr)
        parents = a.get("Parent", "").split(",")

        for parent in parents:
            if parent in rna_to_gene:
                rows.add((rna_to_gene[parent], chrom, int(start), int(end), strand))

with open(out, "w", encoding="utf-8") as w:
    w.write("GeneID\tChr\tStart\tEnd\tStrand\n")
    for gene, chrom, start, end, strand in sorted(rows, key=lambda x: (x[1], x[2], x[3], x[0])):
        w.write(f"{gene}\t{chrom}\t{start}\t{end}\t{strand}\n")

print("Created:", out)
print("Exon rows:", len(rows))
print("Unique genes:", len(set(r[0] for r in rows)))
