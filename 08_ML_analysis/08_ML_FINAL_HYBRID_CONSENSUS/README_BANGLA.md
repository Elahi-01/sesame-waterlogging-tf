# 07_ML_FINAL_HYBRID_CONSENSUS

এটি তোমার **06_expression_analysis_FINAL_v2** output থেকে বানানো ready-to-run ML package।

## ML design

এখানে **stacking model ব্যবহার করা হয়নি**। তিনটি আলাদা model ব্যবহার করে stability-based consensus/hybrid ranking করা হবে:

1. **Elastic-net / L1 Logistic Regression (LR)** — sparse linear feature selection
2. **Linear SVM** — high-dimensional linear classification
3. **Random Forest (RF)** — nonlinear supporting importance

তারপর তিন model-এর fold-wise feature importance + stability combine করে **ML consensus rank** তৈরি হবে।

### কেন stacking নয়?

Sample মাত্র 12টি, group 4টি, প্রতিটি group-এ 3 replicate। এই `n=12, p>>n` setting-এ stacking/meta-model খুব সহজে overfit করতে পারে। তাই final report-এ ML-কে **supportive prioritization**, independent biological validation নয়—এভাবেই লিখবে।

---

# Input files — already included

`00_input/`-এ তোমার প্রয়োজনীয় সব input already দেওয়া আছে। নতুন করে কোনো file copy করতে হবে না।

### 1. `TF_expression_matrix_VST_260_expressed_TFs.csv`
Expression FINAL pipeline থেকে তৈরি VST matrix।

- samples = 12
- ML features = **260 expressed TF genes**
- original gene-level TF master list = 283
- 23 TF low-count filtering-এর কারণে VST/DESeq2 model matrix-এ নেই

এটা error নয়। ML-এ expression evidence থাকা 260 TF ব্যবহার হবে। Annotation file-এ 283 TF retained আছে।

### 2. `metadata.csv`
চার group:

- WS_CK0 = 3
- WS_S36 = 3
- WT_CK0 = 3
- WT_S36 = 3

### 3. `all_283_TFs_expression_statistics.csv`
WS, WT, interaction, TF category, WT-stronger flags ইত্যাদি।

**Important:** এগুলো ML training-এর আগে feature selection-এ ব্যবহার হয় না। ML evaluation শেষ হওয়ার পরে biological annotation হিসেবে merge করা হয়। এতে DEG-based information leakage কমে।

### 4. `TF_master_table_gene_level.tsv`
Gene_ID, New_name, Family, protein/transcript ID, chromosome ইত্যাদি।

---

# Windows-এ কীভাবে run করবে

ZIP extract করো। তারপর:

**`RUN_ME_WINDOWS.bat` double-click করো।**

এটা automatically:

1. `.venv` তৈরি করবে
2. Python packages install করবে
3. publication-mode ML চালাবে
4. সব table + figure export করবে

Full run-এ default:

- Outer CV = **Repeated Stratified 3-fold × 20 repeats** = 60 outer test folds
- Inner CV = **2-fold** hyperparameter tuning
- Permutation sanity test = **100 permutations/model**
- random seed fixed
- no GUI/Tkinter backend (`Agg`)

প্রথমবার run machine অনুযায়ী কয়েক মিনিট থেকে বেশি সময় নিতে পারে। Terminal বন্ধ করবে না।

### আগে quick check করতে চাইলে

`RUN_QUICK_TEST_WINDOWS.bat`

এটা শুধু code/environment check-এর জন্য। Quick-test result final report-এ ব্যবহার করবে না। Final report-এর জন্য আবার `RUN_ME_WINDOWS.bat` চালাবে।

---

# Main result folders

## `01_data_QC/`

- `ML_input_QC_summary.csv`
- `metadata_used.csv`
- `constant_features_removed.csv`
- `ML_input_PCA_coordinates.csv`

## `02_nested_CV/`

- `nested_CV_fold_metrics.csv`
- `nested_CV_out_of_fold_predictions.csv`
- `nested_CV_best_parameters_by_fold.csv`
- `fixed_model_permutation_sanity_test.csv`

## `03_model_importance/`

- `LR_feature_importance_stability.csv`
- `SVM_feature_importance_stability.csv`
- `RF_feature_importance_stability.csv`

প্রত্যেক model-এর জন্য mean importance, SD, top-30 selection frequency, stability score, rank থাকবে।

## `04_consensus_ranking/`

সবচেয়ে important ML output:

- **`ML_consensus_ranking_all_expressed_TFs.csv`**
- `ML_consensus_top50_TFs.csv`
- `model_rank_spearman_correlation.csv`

Main columns:

- `LR_rank`
- `SVM_rank`
- `RF_rank`
- `LR/SVM/RF_stability_score`
- **`ML_consensus_score`**
- **`ML_consensus_rank`**
- Gene name + family

## `05_biological_integration/`

ML evaluation-এর পরে expression evidence merge করা হবে:

- `ML_ranking_with_expression_and_interaction_support.csv`
- `tolerance_eligible_TFs_ranked_by_ML.csv`
- **`ML_shortlist_top5_each_family_PRE_PATHWAY.csv`**
- **`ML_provisional_top2_each_family_PRE_PATHWAY_NOT_FINAL.csv`**

### খুব গুরুত্বপূর্ণ

`ML_provisional_top2_each_family_PRE_PATHWAY_NOT_FINAL.csv` = **final 6 hub gene না**।

এটা পরের GO/KEGG + marker/network analysis-এর input shortlist হিসেবে ব্যবহার করবে। Pathway/network evidence শেষে final 2 bZIP + 2 WRKY + 2 ERF/AP2 নির্ধারণ করবে।

## `06_figures/`

সব figure দুই format-এ export হবে:

- **PNG 600 dpi**
- **vector PDF**

Figures:

1. `Fig01_ML_input_PCA`
2. `Fig02_nestedCV_balanced_accuracy`
3. `Fig03a_LR_repeated_OOF_confusion`
4. `Fig03b_SVM_repeated_OOF_confusion`
5. `Fig03c_RF_repeated_OOF_confusion`
6. `Fig04_top_consensus_TFs`
7. `Fig05_model_feature_agreement`
8. `Fig06_permutation_sanity_test`
9. `Fig07_pre_pathway_family_shortlist`

Figures clean matplotlib-only publication style-এ export হবে; seaborn ব্যবহার করা হয়নি।

## `07_report_tables/`

- `Table_ML_nested_CV_performance_summary.csv`
- `Table_permutation_sanity_summary.csv`
- `Table_full_data_model_parameters_NOT_performance.csv`
- `software_versions.csv`

## `08_models/`

Reproducibility-এর জন্য tuned full-data model save হবে:

- `LR_full_data_model.joblib`
- `SVM_full_data_model.joblib`
- `RF_full_data_model.joblib`

**Full-data fitted model score performance হিসেবে report করবে না।** Performance report করতে হবে nested outer-CV table থেকে।

---

# Run শেষে প্রথমে কোন file দেখবে?

**`ML_RUN_SUMMARY.txt`**

এখানে থাকবে:

- sample/features
- nested-CV model performance
- permutation-test p-values
- top 10 consensus TF
- final-use warning

এরপর দেখবে:

1. `07_report_tables/Table_ML_nested_CV_performance_summary.csv`
2. `04_consensus_ranking/ML_consensus_ranking_all_expressed_TFs.csv`
3. `05_biological_integration/ML_shortlist_top5_each_family_PRE_PATHWAY.csv`
4. `06_figures/`

---

# Report-এ কী claim করবে?

Safe wording:

> Machine learning was used as a supportive feature-prioritization framework. Elastic-net logistic regression, linear support vector machine, and random forest models were evaluated using repeated nested stratified cross-validation. Fold-wise feature importance and selection stability were aggregated into a consensus ML ranking. Because the RNA-seq dataset contained only 12 biological samples, ML results were interpreted as prioritization evidence rather than independent biological validation.

Final candidate selection-এর জন্য ML-এর পরে GO/KEGG, marker-gene association, network evidence এবং qRT-PCR/future validation প্রয়োজন।
