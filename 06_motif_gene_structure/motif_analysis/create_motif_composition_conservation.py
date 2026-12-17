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

summary_file = os.path.join(out_dir, "MEME_motif_summary_table.tsv")
site_file = os.path.join(out_dir, "MEME_motif_site_table.tsv")
composition_file = os.path.join(out_dir, "MEME_motif_composition_table.tsv")
conservation_file = os.path.join(out_dir, "MEME_motif_conservation_table.tsv")
text_summary_file = os.path.join(out_dir, "MEME_family_specific_structure_summary.txt")

def local_tag(elem):
    return elem.tag.split("}", 1)[-1] if "}" in elem.tag else elem.tag

def read_fasta_lengths(path):
    lengths = {}
    current = None
    seq = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current:
                    lengths[current] = len("".join(seq))
                current = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
        if current:
            lengths[current] = len("".join(seq))
    return lengths

def motif_clean_name(motif_id, fallback_index):
    m = re.search(r"(\d+)", motif_id)
    if m:
        return "Motif" + m.group(1)
    return "Motif" + str(fallback_index)

all_family_text = []

with open(summary_file, "w", encoding="utf-8") as summary, \
     open(site_file, "w", encoding="utf-8") as site, \
     open(composition_file, "w", encoding="utf-8") as comp, \
     open(conservation_file, "w", encoding="utf-8") as cons:

    summary.write("Family\tMotif_ID\tMEME_ID\tWidth_aa\tSites\tE_value\n")
    site.write("Family\tGene_ID\tMotif_ID\tStart_aa\tEnd_aa\tWidth_aa\tP_value\n")
    comp.write("Family\tGene_ID\tProtein_length_aa\tMotif_count\tMotif_order\tMotif_positions\n")
    cons.write("Family\tMotif_ID\tTotal_genes\tGenes_with_motif\tConservation_percent\tConservation_level\n")

    for fam, paths in families.items():
        xml_path = paths["xml"]
        fasta_path = paths["fasta"]

        if not os.path.exists(xml_path):
            print("Missing XML:", xml_path)
            continue

        protein_lengths = read_fasta_lengths(fasta_path)
        total_genes = len(protein_lengths)

        root = ET.parse(xml_path).getroot()

        seq_map = {}
        for elem in root.iter():
            if local_tag(elem) == "sequence":
                sid = elem.attrib.get("id", "")
                name = elem.attrib.get("name", sid)
                seq_map[sid] = name

        gene_motifs = defaultdict(list)
        motif_gene_set = defaultdict(set)
        motif_info = {}

        motif_index = 0
        for motif in root.iter():
            if local_tag(motif) != "motif":
                continue

            motif_index += 1
            meme_id = motif.attrib.get("id", f"motif_{motif_index}")
            motif_id = motif_clean_name(meme_id, motif_index)
            width = int(float(motif.attrib.get("width", "0")))
            sites = motif.attrib.get("sites", "NA")
            evalue = motif.attrib.get("e_value", motif.attrib.get("evalue", "NA"))

            motif_info[motif_id] = {
                "meme_id": meme_id,
                "width": width,
                "sites": sites,
                "evalue": evalue
            }

            summary.write(f"{fam}\t{motif_id}\t{meme_id}\t{width}\t{sites}\t{evalue}\n")

            for child in motif.iter():
                if local_tag(child) == "contributing_site":
                    seq_id = child.attrib.get("sequence_id", "NA")
                    gene = seq_map.get(seq_id, seq_id)

                    pos_raw = child.attrib.get("position", "0")
                    try:
                        start = int(pos_raw) + 1
                    except:
                        start = 1

                    end = start + width - 1
                    pval = child.attrib.get("pvalue", child.attrib.get("p_value", "NA"))

                    gene_motifs[gene].append((start, end, motif_id, pval, width))
                    motif_gene_set[motif_id].add(gene)

                    site.write(f"{fam}\t{gene}\t{motif_id}\t{start}\t{end}\t{width}\t{pval}\n")

        for gene in sorted(protein_lengths.keys()):
            motifs = sorted(gene_motifs.get(gene, []), key=lambda x: x[0])
            motif_count = len(motifs)
            motif_order = "-".join([m[2] for m in motifs]) if motifs else "NA"
            motif_positions = ";".join([f"{m[2]}:{m[0]}-{m[1]}" for m in motifs]) if motifs else "NA"

            comp.write(f"{fam}\t{gene}\t{protein_lengths[gene]}\t{motif_count}\t{motif_order}\t{motif_positions}\n")

        family_lines = []
        family_lines.append(f"{fam}: Total genes analysed = {total_genes}.")

        conserved_list = []
        core_list = []
        accessory_list = []

        for motif_id in sorted(motif_info.keys(), key=lambda x: int(re.search(r'\d+', x).group())):
            genes_with = len(motif_gene_set[motif_id])
            percent = (genes_with / total_genes) * 100 if total_genes else 0

            if percent >= 80:
                level = "Core/highly conserved"
                core_list.append(f"{motif_id} ({percent:.2f}%)")
            elif percent >= 50:
                level = "Conserved"
                conserved_list.append(f"{motif_id} ({percent:.2f}%)")
            elif percent >= 20:
                level = "Moderately conserved"
            else:
                level = "Accessory/low-frequency"

            cons.write(f"{fam}\t{motif_id}\t{total_genes}\t{genes_with}\t{percent:.2f}\t{level}\n")

        if core_list:
            family_lines.append("Core/highly conserved motifs: " + ", ".join(core_list) + ".")
        if conserved_list:
            family_lines.append("Additional conserved motifs: " + ", ".join(conserved_list) + ".")
        family_lines.append("Motifs with lower conservation may represent family- or subgroup-specific structural diversification among sesame TF proteins.")
        all_family_text.append("\n".join(family_lines))

with open(text_summary_file, "w", encoding="utf-8") as out:
    out.write("MEME motif conservation and family-specific structure summary\n")
    out.write("=" * 70 + "\n\n")
    out.write("\n\n".join(all_family_text))
    out.write("\n\nGeneral interpretation:\n")
    out.write("Motifs conserved in most members of a TF family indicate shared family-level structural features and likely correspond to conserved functional domains. Motifs present only in a subset of genes suggest subgroup-specific diversification, which may contribute to functional specialization under stress-related regulatory pathways.\n")

print("Created:")
print(summary_file)
print(site_file)
print(composition_file)
print(conservation_file)
print(text_summary_file)
