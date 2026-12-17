#!/usr/bin/env python3
from collections import defaultdict
from urllib.parse import unquote

validated_file = "03_domain_validation/final_validated_TF_genes.tsv"
gff_file = "00_genome/sesame_annotation.gff"
protein_fasta = "00_genome/sesame_protein.faa"

out_master = "04_master_table/TF_master_table.tsv"
out_bzip = "04_master_table/bZIP_master_table.tsv"
out_wrky = "04_master_table/WRKY_master_table.tsv"
out_erf = "04_master_table/ERF_AP2_master_table.tsv"
out_unmapped = "04_master_table/unmapped_proteins.txt"

prefix = {
    "bZIP": "SibZIP",
    "WRKY": "SiWRKY",
    "ERF_AP2": "SiERF"
}

family_order = {
    "bZIP": 1,
    "WRKY": 2,
    "ERF_AP2": 3
}

def parse_attrs(attr_text):
    attrs = {}
    for item in attr_text.strip().split(";"):
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k] = unquote(v)
    return attrs

# Read validated protein IDs
validated = []
with open(validated_file, encoding="utf-8") as f:
    header = f.readline().rstrip("\n").split("\t")
    protein_idx = header.index("Protein_ID")
    family_idx = header.index("Family")
    for line in f:
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        validated.append((parts[protein_idx], parts[family_idx]))

# Protein length from FASTA
protein_length = {}
current_id = None
seq = []

with open(protein_fasta, encoding="utf-8") as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_id:
                protein_length[current_id] = len("".join(seq))
            current_id = line[1:].split()[0]
            seq = []
        else:
            seq.append(line)

if current_id:
    protein_length[current_id] = len("".join(seq))

# Parse GFF
genes = {}
rna_to_gene = {}
protein_to_rna = {}

with open(gff_file, encoding="utf-8") as f:
    for line in f:
        if not line.strip() or line.startswith("#"):
            continue

        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue

        seqid, source, feature, start, end, score, strand, phase, attr_text = parts
        attrs = parse_attrs(attr_text)

        if feature == "gene":
            gene_gff_id = attrs.get("ID", "")
            gene_name = attrs.get("gene") or attrs.get("Name") or gene_gff_id
            genes[gene_gff_id] = {
                "Gene_ID": gene_name,
                "GFF_Gene_ID": gene_gff_id,
                "Chr": seqid,
                "Start": int(start),
                "End": int(end),
                "Strand": strand
            }

        elif feature == "mRNA":
            rna_id = attrs.get("ID", "")
            parent_gene = attrs.get("Parent", "")
            if rna_id and parent_gene:
                rna_to_gene[rna_id] = parent_gene

        elif feature == "CDS":
            protein_id = attrs.get("protein_id", "")
            parent_rna = attrs.get("Parent", "")
            if protein_id and parent_rna:
                protein_to_rna[protein_id] = parent_rna

# Build master rows
rows = []
unmapped = []

for protein_id, family in validated:
    rna_id = protein_to_rna.get(protein_id, "NA")
    gff_gene_id = rna_to_gene.get(rna_id, "NA")
    gene_info = genes.get(gff_gene_id)

    if gene_info is None:
        unmapped.append(protein_id)
        row = {
            "Gene_ID": "NA",
            "New_name": "NA",
            "Family": family,
            "Protein_ID": protein_id,
            "Transcript_ID": rna_id,
            "GFF_Gene_ID": gff_gene_id,
            "Chr": "NA",
            "Start": "NA",
            "End": "NA",
            "Strand": "NA",
            "Protein_length": protein_length.get(protein_id, "NA")
        }
    else:
        row = {
            "Gene_ID": gene_info["Gene_ID"],
            "New_name": "NA",
            "Family": family,
            "Protein_ID": protein_id,
            "Transcript_ID": rna_id.replace("rna-", ""),
            "GFF_Gene_ID": gene_info["GFF_Gene_ID"],
            "Chr": gene_info["Chr"],
            "Start": gene_info["Start"],
            "End": gene_info["End"],
            "Strand": gene_info["Strand"],
            "Protein_length": protein_length.get(protein_id, "NA")
        }

    rows.append(row)

# Sort family-wise by chromosome and position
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

rows = sorted(rows, key=sort_key)

# Assign new names
counter = defaultdict(int)
for row in rows:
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
    with open(path, "w", encoding="utf-8") as out:
        out.write("\t".join(header) + "\n")
        for row in data:
            out.write("\t".join(str(row[h]) for h in header) + "\n")

write_table(out_master, rows)
write_table(out_bzip, [r for r in rows if r["Family"] == "bZIP"])
write_table(out_wrky, [r for r in rows if r["Family"] == "WRKY"])
write_table(out_erf, [r for r in rows if r["Family"] == "ERF_AP2"])

with open(out_unmapped, "w", encoding="utf-8") as out:
    for pid in unmapped:
        out.write(pid + "\n")

print("TF master table created successfully.")
print("Total:", len(rows))
print("bZIP:", sum(1 for r in rows if r["Family"] == "bZIP"))
print("WRKY:", sum(1 for r in rows if r["Family"] == "WRKY"))
print("ERF_AP2:", sum(1 for r in rows if r["Family"] == "ERF_AP2"))
print("Unmapped proteins:", len(unmapped))
