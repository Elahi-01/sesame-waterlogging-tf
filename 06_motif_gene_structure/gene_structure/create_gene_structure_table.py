#!/usr/bin/env python3
import os
from collections import defaultdict

master_file = "04_master_table/TF_master_table_gene_level.tsv"
gff_file = "00_genome/sesame_annotation.gff"

out_dir = "06_motif_gene_structure/gene_structure/tables"
os.makedirs(out_dir, exist_ok=True)

out_file = f"{out_dir}/TF_gene_structure_table.tsv"

def parse_attr(attr):
    d = {}
    for item in attr.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
    return d

selected_by_transcript = {}
selected_by_parent_id = {}

with open(master_file, encoding="utf-8") as f:
    header = f.readline().strip().split("\t")
    col = {name: i for i, name in enumerate(header)}

    for line in f:
        parts = line.rstrip("\n").split("\t")
        tid = parts[col["Transcript_ID"]]

        info = {
            "Gene_ID": parts[col["Gene_ID"]],
            "New_name": parts[col["New_name"]],
            "Family": parts[col["Family"]],
            "Protein_ID": parts[col["Protein_ID"]],
            "Transcript_ID": tid,
            "Chr": parts[col["Chr"]],
            "Gene_start": int(parts[col["Start"]]),
            "Gene_end": int(parts[col["End"]]),
            "Strand": parts[col["Strand"]]
        }

        selected_by_transcript[tid] = info

        # GFF Parent may be XM_... or rna-XM_...
        selected_by_parent_id[tid] = tid
        selected_by_parent_id["rna-" + tid] = tid

exons = defaultdict(list)
cds = defaultdict(list)

with open(gff_file, encoding="utf-8") as gff:
    for line in gff:
        if line.startswith("#"):
            continue

        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue

        chrom, source, feature, start, end, score, strand, phase, attr = parts
        start = int(start)
        end = int(end)
        attrs = parse_attr(attr)

        parent_field = attrs.get("Parent", "")
        parents = parent_field.split(",")

        for parent in parents:
            if parent not in selected_by_parent_id:
                continue

            tid = selected_by_parent_id[parent]

            if feature == "exon":
                exons[tid].append((start, end))

            elif feature == "CDS":
                cds[tid].append((start, end))

with open(out_file, "w", encoding="utf-8") as out:
    out.write("Family\tGene_ID\tNew_name\tProtein_ID\tTranscript_ID\tChr\tGene_start\tGene_end\tStrand\tGene_length_bp\tExon_count\tCDS_count\tIntron_count\tExon_positions\tCDS_positions\tIntron_positions\n")

    for tid, info in selected_by_transcript.items():
        exon_list = sorted(exons.get(tid, []))
        cds_list = sorted(cds.get(tid, []))

        # If exon feature is absent, use CDS blocks as structural blocks
        if not exon_list:
            exon_list = cds_list[:]

        introns = []
        if len(exon_list) > 1:
            for i in range(len(exon_list) - 1):
                intron_start = exon_list[i][1] + 1
                intron_end = exon_list[i + 1][0] - 1
                if intron_start <= intron_end:
                    introns.append((intron_start, intron_end))

        gene_len = info["Gene_end"] - info["Gene_start"] + 1

        exon_pos = ";".join([f"{a}-{b}" for a, b in exon_list]) if exon_list else "NA"
        cds_pos = ";".join([f"{a}-{b}" for a, b in cds_list]) if cds_list else "NA"
        intron_pos = ";".join([f"{a}-{b}" for a, b in introns]) if introns else "NA"

        out.write(
            f"{info['Family']}\t{info['Gene_ID']}\t{info['New_name']}\t{info['Protein_ID']}\t{tid}\t"
            f"{info['Chr']}\t{info['Gene_start']}\t{info['Gene_end']}\t{info['Strand']}\t{gene_len}\t"
            f"{len(exon_list)}\t{len(cds_list)}\t{len(introns)}\t{exon_pos}\t{cds_pos}\t{intron_pos}\n"
        )

print("Gene structure table created:")
print(out_file)
print("Total TF genes:", len(selected_by_transcript))
print("Genes with exon/CDS:", sum(1 for tid in selected_by_transcript if exons.get(tid) or cds.get(tid)))
