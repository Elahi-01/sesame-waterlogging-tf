#!/usr/bin/env python3
import os
import pandas as pd

input_file = "06_motif_gene_structure/gene_structure/tables/TF_gene_structure_table.tsv"
out_file = "06_motif_gene_structure/gene_structure/tables/TF_gene_structure_family_summary.tsv"

df = pd.read_csv(input_file, sep="\t")

summary = df.groupby("Family").agg(
    Total_genes=("New_name", "count"),
    Min_gene_length_bp=("Gene_length_bp", "min"),
    Max_gene_length_bp=("Gene_length_bp", "max"),
    Mean_gene_length_bp=("Gene_length_bp", "mean"),
    Min_exon_count=("Exon_count", "min"),
    Max_exon_count=("Exon_count", "max"),
    Mean_exon_count=("Exon_count", "mean"),
    Min_intron_count=("Intron_count", "min"),
    Max_intron_count=("Intron_count", "max"),
    Mean_intron_count=("Intron_count", "mean"),
    Intronless_genes=("Intron_count", lambda x: (x == 0).sum())
).reset_index()

for col in summary.columns:
    if "Mean" in col:
        summary[col] = summary[col].round(2)

summary.to_csv(out_file, sep="\t", index=False)

os.makedirs("report_outputs/tables", exist_ok=True)
summary.to_csv("report_outputs/tables/TF_gene_structure_family_summary.tsv", sep="\t", index=False)

print("Created:")
print(out_file)
print("report_outputs/tables/TF_gene_structure_family_summary.tsv")
print()
print(summary.to_string(index=False))
