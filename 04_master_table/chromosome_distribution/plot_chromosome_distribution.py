#!/usr/bin/env python3
import pandas as pd
import matplotlib.pyplot as plt
import os

input_file = "04_master_table/chromosome_distribution/Family_chromosome_wise_TF_count.tsv"

out_dir = "report_outputs/figures"
os.makedirs(out_dir, exist_ok=True)

out_png = os.path.join(out_dir, "chromosome_wise_TF_distribution.png")
out_pdf = os.path.join(out_dir, "chromosome_wise_TF_distribution.pdf")

df = pd.read_csv(input_file, sep="\t", header=None, names=["Chr", "Family", "Count"])

df["Count"] = pd.to_numeric(df["Count"], errors="coerce")
df = df.dropna(subset=["Count"])
df["Count"] = df["Count"].astype(int)

pivot = df.pivot_table(
    index="Chr",
    columns="Family",
    values="Count",
    fill_value=0,
    aggfunc="sum"
)

family_order = ["bZIP", "WRKY", "ERF_AP2"]
pivot = pivot.reindex(columns=[f for f in family_order if f in pivot.columns])
pivot = pivot.sort_index()

ax = pivot.plot(kind="bar", stacked=True, figsize=(12, 6))

plt.xlabel("Chromosome / Sequence ID")
plt.ylabel("Number of TF genes")
plt.title("Chromosomal Distribution of bZIP, WRKY and ERF/AP2 TF Genes in Sesame")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()

plt.savefig(out_png, dpi=300)
plt.savefig(out_pdf)

print("Figure saved:")
print(out_png)
print(out_pdf)
print("Total TF genes plotted:", int(pivot.sum().sum()))
