#!/usr/bin/env python3
import argparse
import csv
import gzip
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

CANDIDATES = [
    ("LOC105165863","SibZIP039","bZIP"),
    ("LOC105170011","SibZIP050","bZIP"),
    ("LOC105163040","SiWRKY027","WRKY"),
    ("LOC105156719","SiWRKY012","WRKY"),
    ("LOC105164363","SiERF075","ERF_AP2"),
    ("LOC105179201","SiERF137","ERF_AP2"),
]

def eprint(*a, **k):
    print(*a, file=sys.stderr, **k)

def open_text(path):
    path = str(path)
    if path.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")

def parse_attrs(s):
    out = {}
    for item in s.strip().split(";"):
        if not item:
            continue
        if "=" in item:
            k,v = item.split("=",1)
            out[k] = unquote(v)
    return out

def wrap(seq, width=60):
    return "\n".join(seq[i:i+width] for i in range(0,len(seq),width))

def revcomp(seq):
    tbl = str.maketrans("ACGTRYMKBDHVacgtrymkbdhvNn",
                        "TGCAYRKMVHDBtgcayrkmvhdbNn")
    return seq.translate(tbl)[::-1]

def choose_file(genome_dir, preferred, patterns):
    p = genome_dir / preferred
    if p.exists():
        return p
    hits = []
    for pat in patterns:
        hits.extend(genome_dir.glob(pat))
    hits = [x for x in hits if x.is_file()]
    if not hits:
        return None
    # Prefer uncompressed short/simple names
    hits.sort(key=lambda x: (x.suffix == ".gz", len(x.name), x.name))
    return hits[0]

def resolve_inputs(genome_dir):
    return {
        "gff": choose_file(genome_dir, "sesame_annotation.gff",
                           ["*genomic.gff","*genomic.gff.gz","*.gff","*.gff.gz","*.gff3","*.gff3.gz"]),
        "genome": choose_file(genome_dir, "sesame_genome.fna",
                              ["*genomic.fna","*genomic.fna.gz","*.fna","*.fna.gz","*.fa","*.fa.gz"]),
        "cds": choose_file(genome_dir, "sesame_cds.fna",
                           ["*cds_from_genomic.fna","*cds_from_genomic.fna.gz","*cds*.fna","*cds*.fna.gz"]),
        "protein": choose_file(genome_dir, "sesame_protein.faa",
                               ["*protein.faa","*protein.faa.gz","*.faa","*.faa.gz"]),
    }

def parse_gff(gff, targets):
    genes = {}
    transcripts = defaultdict(list)
    cds_rows = defaultdict(list)

    with open_text(gff) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            seqid, source, ftype, start, end, score, strand, phase, attr_s = cols
            attrs = parse_attrs(attr_s)

            dbx = attrs.get("Dbxref","")
            geneid_num = None
            m = re.search(r"(?:^|,)GeneID:(\d+)", dbx)
            if m:
                geneid_num = m.group(1)

            gene_name = attrs.get("gene") or attrs.get("Name") or ""
            idv = attrs.get("ID","")
            parent = attrs.get("Parent","")

            possible = set()
            if gene_name.startswith("LOC"):
                possible.add(gene_name)
            m2 = re.search(r"LOC\d+", idv)
            if m2:
                possible.add(m2.group(0))
            m3 = re.search(r"LOC\d+", parent)
            if m3:
                possible.add(m3.group(0))
            if geneid_num:
                possible.add("LOC"+geneid_num)

            matched = targets.intersection(possible)
            if not matched:
                continue

            for gid in matched:
                rec = {
                    "Gene_ID": gid,
                    "seqid": seqid,
                    "source": source,
                    "feature": ftype,
                    "start": int(start),
                    "end": int(end),
                    "strand": strand,
                    "phase": phase,
                    "ID": idv,
                    "Parent": parent,
                    "Name": attrs.get("Name",""),
                    "gene": attrs.get("gene",""),
                    "product": attrs.get("product",""),
                    "protein_id": attrs.get("protein_id",""),
                    "transcript_id": attrs.get("transcript_id",""),
                    "Dbxref": dbx,
                }
                if ftype == "gene":
                    # Keep the canonical gene row
                    genes[gid] = rec
                elif ftype in ("mRNA","transcript"):
                    transcripts[gid].append(rec)
                elif ftype == "CDS":
                    cds_rows[gid].append(rec)
    return genes, transcripts, cds_rows

def read_selected_fasta(path, wanted_seqids):
    selected = {}
    if not wanted_seqids:
        return selected
    with open_text(path) as fh:
        header = None
        key = None
        chunks = []
        keep = False
        def flush():
            nonlocal header,key,chunks,keep
            if keep and key is not None:
                selected[key] = ("".join(chunks).replace(" ","").replace("\r","").replace("\n",""), header)
        for line in fh:
            if line.startswith(">"):
                flush()
                header = line[1:].strip()
                key = header.split()[0]
                keep = key in wanted_seqids
                chunks = []
            else:
                if keep:
                    chunks.append(line.strip())
        flush()
    return selected

def fasta_gene_matches(header, target_gene):
    num = target_gene.replace("LOC","")
    tests = [
        rf"\[gene={re.escape(target_gene)}\]",
        rf"(?:^|[\s;|]){re.escape(target_gene)}(?:[\s;|]|$)",
        rf"GeneID:{re.escape(num)}(?:\D|$)",
        rf"\[db_xref=GeneID:{re.escape(num)}\]",
    ]
    return any(re.search(t, header, flags=re.I) for t in tests)

def scan_gene_fasta(path, targets):
    by_gene = defaultdict(list)
    with open_text(path) as fh:
        header = None
        chunks = []
        def flush():
            if header is None:
                return
            seq = "".join(chunks).replace(" ","")
            for gid in targets:
                if fasta_gene_matches(header, gid):
                    by_gene[gid].append((header, seq))
        for line in fh:
            if line.startswith(">"):
                flush()
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
        flush()
    return by_gene

def extract_accession(header):
    # NCBI CDS/protein headers usually start with accession or lcl|... and may include protein_id
    m = re.search(r"\[protein_id=([^\]]+)\]", header)
    if m:
        return m.group(1)
    first = header.split()[0]
    if "|" in first:
        first = first.split("|")[-1]
    return first

def primary_fasta_accession(header):
    """Return the first FASTA identifier, normalized for common NCBI headers."""
    first = header.split()[0]
    # Protein FASTA is normally >XP_...; tolerate ref|XP_...| style too.
    if "|" in first:
        parts = [p for p in first.split("|") if p]
        for p in parts:
            if re.match(r"^(?:XP|NP|YP|WP|AP|YP|NP|XP)_\d+(?:\.\d+)?$", p):
                return p
        first = parts[-1] if parts else first
    return first

def scan_protein_fasta_by_accessions(path, gene_to_accessions):
    """Map protein FASTA records to genes using protein_id accessions derived from CDS headers."""
    acc_to_gene = {}
    for gid, accs in gene_to_accessions.items():
        for acc in accs:
            if acc:
                acc_to_gene[acc] = gid
                acc_to_gene[acc.split(".")[0]] = gid

    by_gene = defaultdict(list)
    with open_text(path) as fh:
        header = None
        chunks = []

        def flush():
            if header is None:
                return
            seq = "".join(chunks).replace(" ", "")
            acc = primary_fasta_accession(header)
            gid = acc_to_gene.get(acc) or acc_to_gene.get(acc.split(".")[0])
            if gid:
                by_gene[gid].append((header, seq))

        for line in fh:
            if line.startswith(">"):
                flush()
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
        flush()
    return by_gene

def extract_transcript_id(header):
    for pat in [r"\[transcript_id=([^\]]+)\]", r"\[mrna=([^\]]+)\]"]:
        m = re.search(pat, header)
        if m:
            return m.group(1)
    return ""

def extract_product(header):
    m = re.search(r"\[protein=([^\]]+)\]", header)
    return m.group(1) if m else ""

def write_all_fasta(by_gene, path, kind):
    with open(path,"w",encoding="utf-8") as out:
        for gid, new_name, fam in CANDIDATES:
            recs = by_gene.get(gid,[])
            for i,(header,seq) in enumerate(recs,1):
                acc = extract_accession(header)
                out.write(f">{new_name}|{gid}|{fam}|{kind}_isoform_{i}|{acc}\n")
                out.write(wrap(seq)+"\n")

def choose_representative(recs, kind):
    if not recs:
        return None
    # For CDS choose longest nucleotide; for protein choose longest aa.
    # Ties: deterministic by header.
    return sorted(recs, key=lambda x: (-len(x[1]), x[0]))[0]

def main():
    ap = argparse.ArgumentParser(description="Extract final 6 sesame TF genomic/CDS/protein sequences.")
    ap.add_argument("--genome-dir", required=True, help="Path to 00_genome folder")
    ap.add_argument("--outdir", default=str(Path(__file__).resolve().parent), help="Package output directory")
    args = ap.parse_args()

    genome_dir = Path(str(args.genome_dir).strip().strip('"')).expanduser().resolve()
    outdir = Path(str(args.outdir).strip().strip('"')).expanduser().resolve()
    if not genome_dir.exists():
        raise SystemExit(f"ERROR: genome directory does not exist: {genome_dir}")

    inputs = resolve_inputs(genome_dir)
    missing = [k for k,v in inputs.items() if v is None]
    if missing:
        eprint("Detected files:")
        for k,v in inputs.items():
            eprint(f"  {k:8s}: {v}")
        raise SystemExit("ERROR: could not locate required file(s): " + ", ".join(missing))

    print("Detected input files:")
    for k,v in inputs.items():
        print(f"  {k:8s}: {v}")

    targets = {x[0] for x in CANDIDATES}
    gene_meta = {gid:{"New_name":n,"Family":f} for gid,n,f in CANDIDATES}

    # 1) GFF annotation
    genes, txs, cdsrows = parse_gff(inputs["gff"], targets)

    ann_dir = outdir/"01_annotation"
    gen_dir = outdir/"02_genomic"
    cds_dir = outdir/"03_cds"
    pro_dir = outdir/"04_protein"
    tab_dir = outdir/"05_final_tables"
    qc_dir = outdir/"06_qc"
    for d in [ann_dir,gen_dir,cds_dir,pro_dir,tab_dir,qc_dir]:
        d.mkdir(parents=True, exist_ok=True)

    ann_file = ann_dir/"FINAL6_gene_annotation.tsv"
    with open(ann_file,"w",newline="",encoding="utf-8") as f:
        fields=["Gene_ID","New_name","Family","seqid","start","end","strand","gene_length_bp","Name","Dbxref","n_mRNA_rows","n_CDS_rows"]
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t")
        w.writeheader()
        for gid,new,fam in CANDIDATES:
            r=genes.get(gid,{})
            start=r.get("start","")
            end=r.get("end","")
            w.writerow({
                "Gene_ID":gid,"New_name":new,"Family":fam,
                "seqid":r.get("seqid",""),"start":start,"end":end,"strand":r.get("strand",""),
                "gene_length_bp": (end-start+1) if isinstance(start,int) and isinstance(end,int) else "",
                "Name":r.get("Name",""),"Dbxref":r.get("Dbxref",""),
                "n_mRNA_rows":len(txs.get(gid,[])),"n_CDS_rows":len(cdsrows.get(gid,[]))
            })

    missing_gene_rows = [gid for gid,_,_ in CANDIDATES if gid not in genes]

    # 2) genomic sequences
    seqids = {r["seqid"] for r in genes.values()}
    genome_selected = read_selected_fasta(inputs["genome"], seqids)

    genomic_fa = gen_dir/"FINAL6_genomic_gene_sequences.fasta"
    genomic_records = {}
    with open(genomic_fa,"w",encoding="utf-8") as out:
        for gid,new,fam in CANDIDATES:
            r=genes.get(gid)
            if not r:
                continue
            if r["seqid"] not in genome_selected:
                continue
            contig_seq,_ = genome_selected[r["seqid"]]
            seq = contig_seq[r["start"]-1:r["end"]]
            if r["strand"] == "-":
                seq = revcomp(seq)
            genomic_records[gid]=seq
            out.write(f">{new}|{gid}|{fam}|{r['seqid']}:{r['start']}-{r['end']}({r['strand']})|gene_oriented_5to3\n")
            out.write(wrap(seq)+"\n")

    # 3) CDS and protein mappings
    cds_by_gene = scan_gene_fasta(inputs["cds"], targets)

    # Protein FASTA headers do not necessarily contain LOC Gene_ID.
    # Therefore derive each gene's protein_id accession(s) from the CDS headers,
    # then retrieve the matching XP_/NP_ records from sesame_protein.faa.
    gene_to_protein_ids = {}
    for gid in targets:
        gene_to_protein_ids[gid] = {
            extract_accession(h) for h, s in cds_by_gene.get(gid, []) if extract_accession(h)
        }
    protein_by_gene = scan_protein_fasta_by_accessions(inputs["protein"], gene_to_protein_ids)

    write_all_fasta(cds_by_gene, cds_dir/"FINAL6_all_CDS_isoforms.fasta", "CDS")
    write_all_fasta(protein_by_gene, pro_dir/"FINAL6_all_protein_isoforms.fasta", "protein")

    rep_cds = {}
    rep_pro = {}
    with open(cds_dir/"FINAL6_representative_longest_CDS.fasta","w",encoding="utf-8") as out:
        for gid,new,fam in CANDIDATES:
            rec=choose_representative(cds_by_gene.get(gid,[]),"cds")
            if rec:
                header,seq=rec
                rep_cds[gid]=(header,seq)
                out.write(f">{new}|{gid}|{fam}|representative_longest_CDS|{extract_accession(header)}\n{wrap(seq)}\n")

    with open(pro_dir/"FINAL6_representative_longest_protein.fasta","w",encoding="utf-8") as out:
        for gid,new,fam in CANDIDATES:
            cds_rec = rep_cds.get(gid)
            desired_pid = extract_accession(cds_rec[0]) if cds_rec else ""
            rec = None

            # Prefer the protein that exactly corresponds to the selected longest CDS.
            if desired_pid:
                for h, s in protein_by_gene.get(gid, []):
                    acc = primary_fasta_accession(h)
                    if acc == desired_pid or acc.split(".")[0] == desired_pid.split(".")[0]:
                        rec = (h, s)
                        break

            # Fallback only if exact counterpart cannot be located.
            if rec is None:
                rec=choose_representative(protein_by_gene.get(gid,[]),"protein")

            if rec:
                header,seq=rec
                rep_pro[gid]=(header,seq)
                out.write(f">{new}|{gid}|{fam}|representative_longest_protein|{primary_fasta_accession(header)}\n{wrap(seq)}\n")

    # 4) summary table
    summary_file = tab_dir/"FINAL6_sequence_summary.csv"
    with open(summary_file,"w",newline="",encoding="utf-8") as f:
        fields=[
            "Gene_ID","New_name","Family","Chr_or_scaffold","Start","End","Strand",
            "Genomic_length_bp","N_CDS_isoforms","Representative_CDS_length_bp",
            "Representative_CDS_accession","N_protein_isoforms","Representative_protein_length_aa",
            "Representative_protein_accession","Representative_product"
        ]
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader()
        for gid,new,fam in CANDIDATES:
            r=genes.get(gid,{})
            cr=rep_cds.get(gid)
            pr=rep_pro.get(gid)
            w.writerow({
                "Gene_ID":gid,"New_name":new,"Family":fam,
                "Chr_or_scaffold":r.get("seqid",""),"Start":r.get("start",""),"End":r.get("end",""),"Strand":r.get("strand",""),
                "Genomic_length_bp":len(genomic_records.get(gid,"")) if gid in genomic_records else "",
                "N_CDS_isoforms":len(cds_by_gene.get(gid,[])),
                "Representative_CDS_length_bp":len(cr[1]) if cr else "",
                "Representative_CDS_accession":extract_accession(cr[0]) if cr else "",
                "N_protein_isoforms":len(protein_by_gene.get(gid,[])),
                "Representative_protein_length_aa":len(pr[1]) if pr else "",
                "Representative_protein_accession":primary_fasta_accession(pr[0]) if pr else "",
                "Representative_product":extract_product(pr[0]) if pr else (extract_product(cr[0]) if cr else "")
            })

    # 5) exact final 6 list
    with open(tab_dir/"FINAL_6_GENE_LIST.txt","w",encoding="utf-8") as f:
        for gid,new,fam in CANDIDATES:
            f.write(f"{new}\t{gid}\t{fam}\n")

    # 6) QC
    qc_lines = []
    qc_lines.append("FINAL 6 SEQUENCE EXTRACTION QC")
    qc_lines.append("="*40)
    qc_lines.append(f"GFF:     {inputs['gff']}")
    qc_lines.append(f"Genome:  {inputs['genome']}")
    qc_lines.append(f"CDS:     {inputs['cds']}")
    qc_lines.append(f"Protein: {inputs['protein']}")
    qc_lines.append("")
    ok_all = True
    for gid,new,fam in CANDIDATES:
        gff_ok = gid in genes
        gen_ok = gid in genomic_records
        cds_n = len(cds_by_gene.get(gid,[]))
        pro_n = len(protein_by_gene.get(gid,[]))
        repc = gid in rep_cds
        repp = gid in rep_pro
        length_check = "NA"
        if repc and repp:
            cds_len = len(rep_cds[gid][1])
            pro_len = len(rep_pro[gid][1])
            # CDS may include the terminal stop codon; tolerate one codon's difference.
            diff = abs((cds_len / 3.0) - pro_len)
            length_check = "OK" if diff <= 1.1 else f"CHECK({cds_len}bp/{pro_len}aa)"
        this_ok = gff_ok and gen_ok and repc and repp and (length_check == "OK")
        ok_all = ok_all and this_ok
        qc_lines.append(
            f"{new:10s} {gid} {fam:7s} | GFF={'OK' if gff_ok else 'MISS'} "
            f"| genomic={'OK' if gen_ok else 'MISS'} | CDS_isoforms={cds_n} "
            f"| protein_isoforms={pro_n} | representative={'OK' if repc and repp else 'MISS'} "
            f"| CDS/protein_length={length_check}"
        )
    qc_lines.append("")
    qc_lines.append("STATUS: " + ("PASS - all 6 genes extracted successfully." if ok_all
                                   else "WARNING - one or more genes/files did not map completely. Check rows above."))
    qc_lines.append("")
    qc_lines.append("NOTE:")
    qc_lines.append("Representative CDS/protein = longest sequence among NCBI isoforms mapped to the Gene_ID.")
    qc_lines.append("This matches the project's longest-isoform gene-level strategy unless an earlier master table")
    qc_lines.append("explicitly chose a different representative accession. If so, compare accessions before qRT-PCR use.")
    (qc_dir/"FINAL6_extraction_QC.txt").write_text("\n".join(qc_lines),encoding="utf-8")

    # Save input manifest
    with open(qc_dir/"input_manifest.txt","w",encoding="utf-8") as f:
        for k,v in inputs.items():
            f.write(f"{k}\t{v}\n")

    print("\nFinished.")
    print(f"Main summary: {summary_file}")
    print(f"QC report:    {qc_dir/'FINAL6_extraction_QC.txt'}")
    if ok_all:
        print("STATUS: PASS")
        return 0
    else:
        print("STATUS: WARNING - inspect QC report")
        return 2

if __name__ == "__main__":
    raise SystemExit(main())
