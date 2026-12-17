# 10_FINAL_CANDIDATE_INTEGRATION

এটাই final computational candidate-selection step। আগের completed Expression + ML + Marker + GO/KEGG resultগুলো package-এর `00_input/`-এ already দেয়া আছে। নতুন data copy করতে হবে না।

## Windows-এ কী করবে
ZIP extract করে `RUN_ME_WINDOWS.bat` double-click করো। Internet প্রয়োজন নেই।

## Pipeline কী integrate করবে
1. WT expression / WT-specific বা common-WT-stronger evidence
2. Genotype × treatment interaction evidence
3. Hybrid ML consensus score
4. Curated marker-gene co-expression support
5. Curated GO/KEGG pathway support

সব 17 pre-pathway candidates score হবে। তারপর family-wise exactly 2 bZIP + 2 WRKY + 2 ERF/AP2 candidate select হবে।

## কেন একটাই weight ব্যবহার করা হয়নি
একটি arbitrary scoring formula-র উপর final answer নির্ভর না করার জন্য 3টি prespecified weighting scheme run হয়: Balanced, Biology-heavy এবং ML/Pathway-heavy। Final consensus score = এই 3 score-এর mean। `Selection_stability_n_schemes` দেখাবে candidate 3 scheme-এর কয়টিতে family top-2 হয়েছে।

## GO/KEGG বিষয়ে গুরুত্বপূর্ণ
আগের automatic `Stress_theme_tags` final score-এ ব্যবহার করা হয় না। `config.json`-এর fixed biological keyword list দিয়ে FDR<0.05 GO/KEGG term names নতুন করে curate করা হয়। একই term positive/negative/all co-expression set-এ বারবার থাকলে Gene_ID + Term_ID দিয়ে deduplicate করা হয়।

## Main outputs
- `FINAL_INTEGRATION_SUMMARY.txt`
- `03_integrated_ranking/FINAL_6_candidate_TF_genes.csv`
- `03_integrated_ranking/integrated_candidate_ranking_all17.csv`
- `03_integrated_ranking/weight_sensitivity_analysis.csv`
- `04_report_tables/Table_FINAL_6_candidate_evidence.csv`
- `05_figures/` — 600-dpi PNG + vector PDF

## Interpretation
Integrated score কোনো p-value বা biological validation নয়। এটি transparent computational prioritization। Final genes-এর wet-lab/qRT-PCR validation ভবিষ্যৎ validation step।
