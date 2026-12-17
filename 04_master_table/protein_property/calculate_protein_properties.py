#!/usr/bin/env python3
import csv
from Bio.SeqUtils.ProtParam import ProteinAnalysis

master_file = "04_master_table/TF_master_table_gene_level.tsv"
fasta_file = "04_master_table/final_gene_level_fastas/all_gene_level_TF_proteins.fa"
out_file = "04_master_table/protein_property/Protein_property_table.tsv"

valid_aa = set("ACDEFGHIKLMNPQRSTVWY")

# Read master table information
master = {}
with open(master_file, encoding="utf-8") as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        master[row["Protein_ID"]] = row

# Read FASTA
seqs = {}
current_id = None
seq = []

with open(fasta_file, encoding="utf-8") as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_id:
                seqs[current_id] = "".join(seq)
            current_id = line[1:].split()[0]
            seq = []
        else:
            seq.append(line)

if current_id:
    seqs[current_id] = "".join(seq)

header = [
    "Gene_ID",
    "New_name",
    "Family",
    "Protein_ID",
    "Protein_length_aa",
    "Molecular_weight_Da",
    "Theoretical_pI",
    "Instability_index",
    "GRAVY"
]

with open(out_file, "w", encoding="utf-8", newline="") as out:
    writer = csv.writer(out, delimiter="\t")
    writer.writerow(header)

    for protein_id, row in master.items():
        seq = seqs.get(protein_id, "")
        clean_seq = "".join([aa for aa in seq if aa in valid_aa])

        if clean_seq:
            analysis = ProteinAnalysis(clean_seq)
            mw = round(analysis.molecular_weight(), 2)
            pi = round(analysis.isoelectric_point(), 2)
            instability = round(analysis.instability_index(), 2)
            gravy = round(analysis.gravy(), 3)
            length = len(clean_seq)
        else:
            mw = "NA"
            pi = "NA"
            instability = "NA"
            gravy = "NA"
            length = "NA"

        writer.writerow([
            row["Gene_ID"],
            row["New_name"],
            row["Family"],
            protein_id,
            length,
            mw,
            pi,
            instability,
            gravy
        ])

print("Protein property table created:", out_file)
print("Total proteins processed:", len(master))
