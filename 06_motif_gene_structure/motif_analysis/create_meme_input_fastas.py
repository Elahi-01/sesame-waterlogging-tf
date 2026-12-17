#!/usr/bin/env python3
import os

input_files = {
    "bZIP": "05_phylogeny/input/sesame_bZIP_gene_level_renamed.fa",
    "WRKY": "05_phylogeny/input/sesame_WRKY_gene_level_renamed.fa",
    "ERF_AP2": "05_phylogeny/input/sesame_ERF_AP2_gene_level_renamed.fa"
}

output_files = {
    "bZIP": "06_motif_gene_structure/motif_analysis/input/SibZIP_MEME_input.fa",
    "WRKY": "06_motif_gene_structure/motif_analysis/input/SiWRKY_MEME_input.fa",
    "ERF_AP2": "06_motif_gene_structure/motif_analysis/input/SiERF_AP2_MEME_input.fa"
}

os.makedirs("06_motif_gene_structure/motif_analysis/input", exist_ok=True)

for fam, infile in input_files.items():
    outfile = output_files[fam]
    count = 0

    with open(infile, encoding="utf-8") as f, open(outfile, "w", encoding="utf-8") as out:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line[1:]
                short_name = header.split("|")[0]
                out.write(f">{short_name}\n")
                count += 1
            else:
                out.write(line + "\n")

    print(fam, count, "sequences written to", outfile)
