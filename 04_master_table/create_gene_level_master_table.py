#!/usr/bin/env python3
import csv
from collections import defaultdict

infile = "04_master_table/TF_master_table.tsv"

out_all = "04_master_table/TF_master_table_gene_level.tsv"
out_bzip = "04_master_table/bZIP_master_table_gene_level.tsv"
out_wrky = "04_master_table/WRKY_master_table_gene_level.tsv"
out_erf = "04_master_table/ERF_AP2_master_table_gene_level.tsv"
out_removed = "04_master_table/removed_isoforms.tsv"

family_order = {"bZIP": 1, "WRKY": 2, "ERF_AP2": 3}
prefix = {"bZIP": "SibZIP", "WRKY": "SiWRKY", "ERF_AP2": "SiERF"}

with open(infile, encoding="utf-8") as f:
    reader = csv.DictReader(f, delimiter="\t")
    rows = list(reader)

# Select longest protein isoform per gene locus per family
best = {}
removed = []

for row in rows:
    key = (row["GFF_Gene_ID"], row["Family"])
    try:
        length = int(row["Protein_length"])
    except:
        length = 0

    if key not in best:
        best[key] = row
    else:
        try:
            old_length = int(best[key]["Protein_length"])
        except:
            old_length = 0

        if length > old_length:
            removed.append(best[key])
            best[key] = row
        else:
            removed.append(row)

gene_rows = list(best.values())

def sort_key(row):
    try:
        start = int(row["Start"])
    except:
        start = 10**18
    return (
        family_order.get(row["Family"], 99),
        row["Chr"],
        start,
        row["Protein_ID"]
    )

gene_rows.sort(key=sort_key)

# Reassign new names sequentially after isoform removal
counter = defaultdict(int)
for row in gene_rows:
    fam = row["Family"]
    counter[fam] += 1
    row["New_name"] = f"{prefix[fam]}{counter[fam]:03d}"

header = [
    "Gene_ID",
    "New_name",
    "Family",
    "Protein_ID",
    "Transcript_ID",
    "GFF_Gene_ID",
    "Chr",
    "Start",
    "End",
    "Strand",
    "Protein_length"
]

def write_table(path, data):
    with open(path, "w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=header, delimiter="\t")
        writer.writeheader()
        for row in data:
            writer.writerow({h: row[h] for h in header})

write_table(out_all, gene_rows)
write_table(out_bzip, [r for r in gene_rows if r["Family"] == "bZIP"])
write_table(out_wrky, [r for r in gene_rows if r["Family"] == "WRKY"])
write_table(out_erf, [r for r in gene_rows if r["Family"] == "ERF_AP2"])

with open(out_removed, "w", encoding="utf-8", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=header, delimiter="\t")
    writer.writeheader()
    for row in removed:
        writer.writerow({h: row[h] for h in header})

print("Gene-level TF master table created successfully.")
print("Protein/transcript-level input:", len(rows))
print("Gene-level final:", len(gene_rows))
print("Removed isoforms:", len(removed))
print("bZIP:", sum(1 for r in gene_rows if r["Family"] == "bZIP"))
print("WRKY:", sum(1 for r in gene_rows if r["Family"] == "WRKY"))
print("ERF_AP2:", sum(1 for r in gene_rows if r["Family"] == "ERF_AP2"))
