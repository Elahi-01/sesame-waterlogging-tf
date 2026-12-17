# 06_expression_analysis_FINAL — Sesame waterlogging RNA-seq

এই ZIP-এ তোমার বর্তমান 12টি featureCounts file, clean metadata এবং 283-gene TF master table **already দেওয়া আছে**। তাই unzip করার পর full analysis চালাতে আলাদা input copy করার দরকার নেই।

## সবচেয়ে সহজে run

### Windows
1. ZIP extract করো।
2. 64-bit **Python 3.11+** install আছে কিনা নিশ্চিত করো (`python --version`)।
3. `RUN_ME_WINDOWS.bat` double-click করো।
4. Script নিজে `.venv` বানাবে, packages install করবে এবং `run_all.py` চালাবে।
5. শেষে প্রথমে `analysis_run_summary.txt`, তারপর `06_figures/` এবং `05_TF_DEG_summary/` দেখো।

### Linux / macOS
```bash
chmod +x RUN_ME_LINUX_MAC.sh
./RUN_ME_LINUX_MAC.sh
```

## এই run-এ কী হবে

1. 12 featureCounts merge + strict validation
2. low-count filtering: default `count >= 10` in at least `3` samples
3. library-size, detected-gene, correlation এবং logCPM PCA QC
4. PyDESeq2: `WS_S36 vs WS_CK0`
5. PyDESeq2: `WT_S36 vs WT_CK0`
6. genotype × treatment difference-of-differences:
   `(WT_S36 - WT_CK0) - (WS_S36 - WS_CK0)`
7. 283 gene-level TF list-এর সাথে overlap
8. Common / WS-specific / WT-specific TF summary
9. interaction-supported WT differential-response TF table
10. all-283 TF statistics এবং VST TF expression matrix (ML-এর জন্য useful)

## Input files — already included

`00_input/featurecounts/`-এ 12টা table। প্রত্যেক file-এ `Geneid` + একটি `SRR...` raw integer count column আছে।

`00_input/metadata.csv` columns:
- `Run`
- `sample_id`
- `genotype_label` = sensitive / tolerant
- `treatment` = control / waterlogging
- `time_h`
- `rep`
- `group` = WS_CK0 / WS_S36 / WT_CK0 / WT_S36

`00_input/TF_master_table_gene_level.tsv`-এ 283টি gene-level TF এবং অন্তত `Gene_ID`, `New_name`, `Family` আছে।

**Important:** তোমার original sensitive-waterlogging file name-এ `WT_S36` লেখা ছিল। এই package-এ filename শুধু পরিষ্কার করার জন্য `WS_S36` করে দেওয়া হয়েছে; internal SRR/count data বদলানো হয়নি।

## Output folders

- `01_count_QC/` — combined raw/filtered counts, QC tables, logCPM/correlation/PCA values
- `02_DEG_WS/` — WS all/sig/up/down DEGs + TF-DEGs + normalized counts
- `03_DEG_WT/` — WT all/sig/up/down DEGs + TF-DEGs + normalized counts
- `04_genotype_treatment_interaction/` — difference-of-differences results, significant genes/TFs, normalized/VST matrices
- `05_TF_DEG_summary/` — final responsive TF tables, interaction support, 283-TF statistics, VST TF matrix
- `06_figures/` — QC, volcano, MA, TF summary, heatmap figures
- `analysis_run_summary.txt` — one-page numerical summary
- `pipeline.log` — full run log/error trace

## Threshold change করতে চাইলে
`config.json` edit করো। Default:
- padj / alpha = 0.05
- pairwise |log2FC| > 1
- interaction |difference-of-differences log2FC| > 1
- low-count: count >= 10 in >= 3 samples

## QC-only test
PyDESeq2 install করার আগেই input/merge/QC test করতে:
```bash
python run_all.py --qc-only
```
Windows-এ `RUN_QC_ONLY_WINDOWS.bat`-ও আছে।

## ML-এর জন্য কোন file নেবে?
Full run successful হলে প্রথম preference:
`05_TF_DEG_summary/TF_expression_matrix_VST_283genes.csv`

এখানে rows = 283 TF genes, columns = 12 samples। ML script-এর orientation অনুযায়ী transpose করতে হতে পারে। Raw count দিয়ে classifier চালিও না।

## Interpretation note
`WT-specific` মানে pairwise WT test significant এবং WS pairwise test not-significant — এটা descriptive category। Stronger statistical support দেখতে `Interaction_significant` / `WT_differential_response_supported` columns ব্যবহার করো।

## যদি run fail করে
`pipeline.log`-এর শেষ 30–50 line দেখো। Most common causes:
- Python version পুরোনো
- internet না থাকায় pip install হয়নি
- input filename/data বদলে গেছে
- metadata Run আর featureCounts column match করছে না
