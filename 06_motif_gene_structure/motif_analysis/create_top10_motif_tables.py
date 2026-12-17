#!/usr/bin/env python3
import os
import re
import xml.etree.ElementTree as ET
from collections import defaultdict

families = {
    "bZIP": {
        "xml": "06_motif_gene_structure/motif_analysis/meme_results/bZIP/meme.xml",
        "fasta": "06_motif_gene_structure/motif_analysis/input/SibZIP_MEME_input.fa"
    },
    "WRKY": {
        "xml": "06_motif_gene_structure/motif_analysis/meme_results/WRKY/meme.xml",
        "fasta": "06_motif_gene_structure/motif_analysis/input/SiWRKY_MEME_input.fa"
    },
    "ERF_AP2": {
        "xml": "06_motif_gene_structure/motif_analysis/meme_results/ERF_AP2/meme.xml",
        "fasta": "06_motif_gene_structure/motif_analysis/input/SiERF_AP2_MEME_input.fa"
    }
}

out_dir = "06_motif_gene_structure/motif_analysis/tables"
os.makedirs(out_dir, exist_ok=True)

summary_file = f"{out_dir}/TOP10_MEME_motif_summary_table.tsv"
site_file = f"{out_dir}/TOP10_MEME_motif_site_table.tsv"
composition_file = f"{out_dir}/TOP10_MEME_motif_composition_table.tsv"
conservation_file = f"{out_dir}/TOP10_MEME_motif_conservation_table.tsv"
text_summary_file = f"{out_dir}/TOP10_MEME_family_specific_structure_summary.txt"

def local_tag(elem):
    return elem.tag.split("}", 1)[-1] if "}" in elem.tag else elem.tag

def read_fasta_lengths(path):
    lengths = {}
    name = None
    seq = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    lengths[name] = len("".join(seq))
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
        if name:
            lengths[name] = len("".join(seq))
    return lengths

def safe_float(x):
    try:
        return float(x)
    except:
        return 999999999.0

all_text = []

with open(summary_file, "w", encoding="utf-8") as summary, \
     open(site_file, "w", encoding="utf-8") as site, \
     open(composition_file, "w", encoding="utf-8") as comp, \
     open(conservation_file, "w", encoding="utf-8") as cons:

    summary.write("Family\tMotif_ID\tOriginal_MEME_ID\tWidth_aa\tSites\tE_value\n")
    site.write("Family\tGene_ID\tMotif_ID\tStart_aa\tEnd_aa\tWidth_aa\tP_value\n")
    comp.write("Family\tGene_ID\tProtein_length_aa\tTop10_Motif_count\tMotif_order\tMotif_positions\n")
    cons.write("Family\tMotif_ID\tTotal_genes\tGenes_with_motif\tConservation_percent\tConservation_level\n")

    for fam, paths in families.items():
        root = ET.parse(paths["xml"]).getroot()
        protein_lengths = read_fasta_lengths(paths["fasta"])
        total_genes = len(protein_lengths)

        seq_map = {}
        for elem in root.iter():
            if local_tag(elem) == "sequence":
                sid = elem.attrib.get("id", "")
                name = elem.attrib.get("name", sid)
                seq_map[sid] = name

        motif_elements = []
        for motif in root.iter():
            if local_tag(motif) == "motif":
                evalue = motif.attrib.get("e_value", motif.attrib.get("evalue", "999999999"))
                motif_elements.append((safe_float(evalue), motif))

        motif_elements = sorted(motif_elements, key=lambda x: x[0])[:10]

        gene_motifs = defaultdict(list)
        motif_gene_set = defaultdict(set)
        fam_text_lines = [f"{fam}: {total_genes} sesame proteins were analysed, and the top 10 MEME motifs were retained for structural comparison."]

        for idx, (ev, motif) in enumerate(motif_elements, start=1):
            motif_id = f"Motif{idx}"
            meme_id = motif.attrib.get("id", f"motif_{idx}")
            width = int(float(motif.attrib.get("width", "0")))
            sites = motif.attrib.get("sites", "NA")
            evalue = motif.attrib.get("e_value", motif.attrib.get("evalue", "NA"))

            summary.write(f"{fam}\t{motif_id}\t{meme_id}\t{width}\t{sites}\t{evalue}\n")

            for child in motif.iter():
                if local_tag(child) == "contributing_site":
                    seq_id = child.attrib.get("sequence_id", "NA")
                    gene = seq_map.get(seq_id, seq_id)
                    pos = int(child.attrib.get("position", "0")) + 1
                    end = pos + width - 1
                    pval = child.attrib.get("pvalue", child.attrib.get("p_value", "NA"))

                    gene_motifs[gene].append((pos, end, motif_id, pval, width))
                    motif_gene_set[motif_id].add(gene)
                    site.write(f"{fam}\t{gene}\t{motif_id}\t{pos}\t{end}\t{width}\t{pval}\n")

        core = []
        conserved = []
        moderate = []
        low = []

        for i in range(1, 11):
            motif_id = f"Motif{i}"
            genes_with = len(motif_gene_set[motif_id])
            percent = (genes_with / total_genes) * 100 if total_genes else 0

            if percent >= 80:
                level = "Core/highly conserved"
                core.append(f"{motif_id} ({percent:.2f}%)")
            elif percent >= 50:
                level = "Conserved"
                conserved.append(f"{motif_id} ({percent:.2f}%)")
            elif percent >= 20:
                level = "Moderately conserved"
                moderate.append(f"{motif_id} ({percent:.2f}%)")
            else:
                level = "Accessory/low-frequency"
                low.append(f"{motif_id} ({percent:.2f}%)")

            cons.write(f"{fam}\t{motif_id}\t{total_genes}\t{genes_with}\t{percent:.2f}\t{level}\n")

        for gene in sorted(protein_lengths.keys()):
            motifs = sorted(gene_motifs.get(gene, []), key=lambda x: x[0])
            motif_order = "-".join([m[2] for m in motifs]) if motifs else "NA"
            motif_positions = ";".join([f"{m[2]}:{m[0]}-{m[1]}" for m in motifs]) if motifs else "NA"
            comp.write(f"{fam}\t{gene}\t{protein_lengths[gene]}\t{len(motifs)}\t{motif_order}\t{motif_positions}\n")

        if core:
            fam_text_lines.append("Core/highly conserved motifs: " + ", ".join(core) + ".")
        if conserved:
            fam_text_lines.append("Additional conserved motifs: " + ", ".join(conserved) + ".")
        if moderate:
            fam_text_lines.append("Moderately conserved motifs: " + ", ".join(moderate) + ".")
        if low:
            fam_text_lines.append("Low-frequency/accessory motifs: " + ", ".join(low) + ".")

        fam_text_lines.append("The presence of shared motifs across most members indicates conserved family-level structure, while variable motif combinations suggest subgroup-specific diversification.")
        all_text.append("\n".join(fam_text_lines))

with open(text_summary_file, "w", encoding="utf-8") as out:
    out.write("Top 10 MEME motif conservation and family-specific structure summary\n")
    out.write("=" * 75 + "\n\n")
    out.write("\n\n".join(all_text))
    out.write("\n\nInterpretation note:\n")
    out.write("Highly conserved motifs likely represent core structural or DNA-binding related features of each transcription factor family. Moderately conserved or low-frequency motifs may indicate subgroup-specific functional divergence among sesame TF proteins.\n")

print("Created top 10 motif tables:")
print(summary_file)
print(site_file)
print(composition_file)
print(conservation_file)
print(text_summary_file)
