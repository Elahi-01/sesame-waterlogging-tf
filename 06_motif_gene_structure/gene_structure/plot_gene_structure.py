#!/usr/bin/env python3
import os
import re
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

input_file = "06_motif_gene_structure/gene_structure/tables/TF_gene_structure_table.tsv"

out_dir = "06_motif_gene_structure/gene_structure/figures"
report_dir = "report_outputs/figures"

os.makedirs(out_dir, exist_ok=True)
os.makedirs(report_dir, exist_ok=True)

df = pd.read_csv(input_file, sep="\t")

def gene_sort_key(gene):
    m = re.search(r"(\d+)$", str(gene))
    return int(m.group(1)) if m else 999999

def parse_blocks(text, gene_start):
    if pd.isna(text) or text == "NA":
        return []
    blocks = []
    for item in str(text).split(";"):
        if not item:
            continue
        try:
            s, e = item.split("-")
            s = int(s) - gene_start + 1
            e = int(e) - gene_start + 1
            blocks.append((s, e))
        except:
            continue
    return blocks

for fam in ["bZIP", "WRKY", "ERF_AP2"]:
    sub = df[df["Family"] == fam].copy()
    sub["sort_key"] = sub["New_name"].apply(gene_sort_key)
    sub = sub.sort_values("sort_key", ascending=False)

    n = len(sub)
    max_len = int(sub["Gene_length_bp"].max())

    fig_height = max(8, n * 0.18)
    fig_width = 14

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    for y, (_, row) in enumerate(sub.iterrows()):
        gene_len = int(row["Gene_length_bp"])
        gene_start = int(row["Gene_start"])

        ax.plot([1, gene_len], [y, y], color="black", linewidth=0.8)

        exon_blocks = parse_blocks(row["Exon_positions"], gene_start)
        cds_blocks = parse_blocks(row["CDS_positions"], gene_start)

        for s, e in exon_blocks:
            width = e - s + 1
            ax.add_patch(Rectangle((s, y - 0.18), width, 0.36,
                                   facecolor="lightgray", edgecolor="black", linewidth=0.3))

        for s, e in cds_blocks:
            width = e - s + 1
            ax.add_patch(Rectangle((s, y - 0.28), width, 0.56,
                                   facecolor="black", edgecolor="black", linewidth=0.3))

    ax.set_yticks(range(n))
    ax.set_yticklabels(sub["New_name"], fontsize=6)
    ax.set_xlabel("Gene length (bp)", fontsize=11)
    ax.set_title(f"Exon-intron structure of sesame {fam} genes", fontsize=13)
    ax.set_xlim(0, max_len + 500)
    ax.set_ylim(-1, n)
    ax.grid(axis="x", linestyle="--", alpha=0.3)

    legend_items = [
        Patch(facecolor="black", edgecolor="black", label="CDS"),
        Patch(facecolor="lightgray", edgecolor="black", label="Exon/UTR"),
    ]
    ax.legend(handles=legend_items, loc="upper right", fontsize=8)

    plt.tight_layout()

    png_out = f"{out_dir}/{fam}_gene_structure.png"
    pdf_out = f"{out_dir}/{fam}_gene_structure.pdf"

    plt.savefig(png_out, dpi=300)
    plt.savefig(pdf_out)
    plt.close()

    os.system(f"cp '{png_out}' '{report_dir}/'")
    os.system(f"cp '{pdf_out}' '{report_dir}/'")

    print(fam, "gene structure figure saved:", png_out, pdf_out)
