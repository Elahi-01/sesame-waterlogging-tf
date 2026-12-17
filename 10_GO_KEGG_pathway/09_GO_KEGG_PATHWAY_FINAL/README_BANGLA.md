# 09_GO_KEGG_PATHWAY_FINAL — Ready to Run

এটা তোমার **final expression + hybrid ML + marker-support** result-এর পরের step।

## কী করতে হবে

Windows:
1. ZIP extract করো।
2. `RUN_ME_WINDOWS.bat` double-click করো।
3. প্রথম run-এ internet on রাখবে।
4. Run শেষ হলে `GO_KEGG_RUN_SUMMARY.txt` দেখবে।
5. পুরো completed folder ZIP করে review-এর জন্য দেবে।

কোনো input আলাদা করে copy করতে হবে না — প্রয়োজনীয় final upstream files `00_input/`-এ already আছে।

## Pipeline কী করবে

### A. Expression-derived gene sets
- WS significant DEGs
- WT significant DEGs
- WT-specific DEGs
- common DEGs
- common but WT-stronger same-direction DEGs
- genotype × treatment interaction FDR genes
- strict interaction genes

Primary DEG cutoff: `padj < 0.05` and `|log2FC| > 1`.

### B. Candidate-associated DEG sets
17 pre-pathway TF candidate-এর expression 12 sample-এর সব expressed gene-এর সঙ্গে Spearman co-expression করা হবে। Primary candidate-associated genes-এর জন্য:
- global `|rho| >= 0.85`
- global BH-FDR `< 0.05`
- WT-only `|rho| >= 0.70`
- direction concordant
- associated gene must belong to the tolerance-associated pool: WT-specific DEG OR common-but-WT-stronger same-direction DEG OR interaction-FDR gene

এটা **co-expression support**, direct regulation নয়।

### C. GO enrichment
প্রথম run-এ UniProtKB REST থেকে `Sesamum indicum` (Taxonomy 4182)-এর GeneID-linked GO annotations download করবে। BP/MF/CC আলাদা enrichment হবে।

GO background = final expression universe-এর **GO-annotated genes only**।

### D. KEGG enrichment
KEGG organism code `sind` ব্যবহার করে KEGG REST থেকে current gene-pathway mapping ও pathway names download করবে।

KEGG background = final expression universe-এর **KEGG-annotated genes only**।

### E. Statistics
- one-sided Fisher exact enrichment
- Benjamini-Hochberg FDR
- main significance: FDR `< 0.05`
- FDR `< 0.10` শুধু exploratory output

### F. Candidate support
17 candidate-এর জন্য:
- direct GO annotation
- direct KEGG pathway annotation
- positive candidate-associated DEG enrichment
- negative candidate-associated DEG enrichment
- stress-theme pathway counts

Output:
`05_candidate_pathway_support/candidate_pathway_support_summary_PRE_FINAL.csv`

**PRE_FINAL মানে final 6 নয়।** Final 2 bZIP + 2 WRKY + 2 ERF/AP2 review-এর পর lock হবে।

## Journal-style figures
`06_figures/`-এ 600-dpi PNG + vector PDF দুই format-এই তৈরি হবে।

Main figures include:
- pathway-analysis gene-set sizes
- WT GO BP dotplot
- WT KEGG dotplot
- WT-specific GO/KEGG
- interaction GO/KEGG
- GO/KEGG annotation coverage
- candidate stress-theme pathway support

## Important
First run-এর internet download যদি firewall/connection-এর জন্য fail করে, `PIPELINE_FAILED.txt` এবং `go_kegg_pipeline.log` পাঠাবে। Cached annotation once downloaded হলে later rerun-এ internet প্রয়োজন হবে না।
