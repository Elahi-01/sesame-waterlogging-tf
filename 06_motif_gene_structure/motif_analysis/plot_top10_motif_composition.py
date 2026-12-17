#!/usr/bin/env python3
import os
import re
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

input_file = "06_motif_gene_structure/motif_analysis/tables/TOP10_MEME_motif_composition_table.tsv"
out_dir = "06_motif_gene_structure/motif_analysis/figures"
report_dir = "report_outputs/figures"

os.makedirs(out_dir, exist_ok=True)
os.makedirs(report_dir, exist_ok=True)

df = pd.read_csv(input_file, sep="\t")

motif_colors = {
    "Motif1": "#1f77b4",
    "Motif2": "#ff7f0e",
    "Motif3": "#2ca02c",
    "Motif4": "#d62728",
    "Motif5": "#9467bd",
    "Motif6": "#8c564b",
    "Motif7": "#e377c2",
    "Motif8": "#7f7f7f",
    "Motif9": "#bcbd22",
    "Motif10": "#17becf"
}

def gene_sort_key(gene):
    m = re.search(r"(\d+)$", str(gene))
    return int(m.group(1)) if m else 999999

def parse_positions(pos_text):
    if pd.isna(pos_text) or pos_text == "NA":
        return []
    items = []
    for part in str(pos_text).split(";"):
        if not part:
            continue
        try:
            motif, loc = part.split(":")
            start, end = loc.split("-")
            items.append((motif, int(start), int(end)))
        except:
            continue
    return items

for fam in ["bZIP", "WRKY", "ERF_AP2"]:
    sub = df[df["Family"] == fam].copy()
    sub["sort_key"] = sub["Gene_ID"].apply(gene_sort_key)
    sub = sub.sort_values("sort_key", ascending=False)

    n = len(sub)
    max_len = int(sub["Protein_length_aa"].max())

    fig_height = max(8, n * 0.18)
    fig_width = 14

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    y_positions = range(n)

    for y, (_, row) in zip(y_positions, sub.iterrows()):
        gene = row["Gene_ID"]
        length = int(row["Protein_length_aa"])

        ax.plot([0, length], [y, y], color="black", linewidth=1.2)

        for motif, start, end in parse_positions(row["Motif_positions"]):
            width = end - start + 1
            color = motif_colors.get(motif, "gray")
            rect = Rectangle((start, y - 0.28), width, 0.56,
                             facecolor=color, edgecolor="black", linewidth=0.3)
            ax.add_patch(rect)

    ax.set_yticks(list(y_positions))
    ax.set_yticklabels(sub["Gene_ID"], fontsize=6)
    ax.set_xlabel("Protein length (amino acids)", fontsize=11)
    ax.set_title(f"Top 10 conserved motif composition of sesame {fam} proteins", fontsize=13)
    ax.set_xlim(0, max_len + 50)
    ax.set_ylim(-1, n)
    ax.grid(axis="x", linestyle="--", alpha=0.3)

    legend_items = [Patch(facecolor=motif_colors[f"Motif{i}"], edgecolor="black", label=f"Motif{i}") for i in range(1, 11)]
    ax.legend(handles=legend_items, loc="upper right", bbox_to_anchor=(1.15, 1.0), fontsize=8)

    plt.tight_layout()

    png_out = f"{out_dir}/{fam}_top10_motif_composition.png"
    pdf_out = f"{out_dir}/{fam}_top10_motif_composition.pdf"

    plt.savefig(png_out, dpi=300)
    plt.savefig(pdf_out)
    plt.close()

    os.system(f"cp '{png_out}' '{report_dir}/'")
    os.system(f"cp '{pdf_out}' '{report_dir}/'")

    print(fam, "figure saved:", png_out, pdf_out)
