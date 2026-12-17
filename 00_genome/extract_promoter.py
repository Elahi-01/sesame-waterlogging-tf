from Bio import SeqIO

genome = "sesame_genome.fna"
gff = "sesame_annotation.gff"

promoter_len = 2000

genes = {
"LOC105165863",
"LOC105170011",
"LOC105163040",
"LOC105156719",
"LOC105164363",
"LOC105179201"
}

seqs = SeqIO.to_dict(SeqIO.parse(genome,"fasta"))

with open(gff) as f:
    for line in f:
        if line.startswith("#"):
            continue

        parts=line.strip().split("\t")

        if len(parts)<9:
            continue

        if parts[2]!="gene":
            continue

        attr=parts[8]

        found=[g for g in genes if g in attr]

        if found:
            gene=found[0]

            chrom=parts[0]
            start=int(parts[3])
            end=int(parts[4])
            strand=parts[6]

            if strand=="+":
                prom_start=max(1,start-promoter_len)
                prom_end=start-1
                promoter=seqs[chrom].seq[prom_start-1:prom_end]

            else:
                prom_start=end+1
                prom_end=end+promoter_len
                promoter=seqs[chrom].seq[prom_start-1:prom_end].reverse_complement()

            with open(gene+"_promoter_2kb.fa","w") as out:
                out.write(f">{gene}_promoter\n{promoter}\n")

            print(gene,"done")
