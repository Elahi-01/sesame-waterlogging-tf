# Result Manifest

After `RUN_ME_WINDOWS.bat`, expected outputs are:

## QC
- `01_data_QC/ML_input_QC_summary.csv`
- `01_data_QC/ML_input_PCA_coordinates.csv`
- `01_data_QC/metadata_used.csv`

## Nested CV
- `02_nested_CV/nested_CV_fold_metrics.csv`
- `02_nested_CV/nested_CV_out_of_fold_predictions.csv`
- `02_nested_CV/nested_CV_best_parameters_by_fold.csv`
- `02_nested_CV/fixed_model_permutation_sanity_test.csv`

## Model feature stability
- `03_model_importance/LR_feature_importance_stability.csv`
- `03_model_importance/SVM_feature_importance_stability.csv`
- `03_model_importance/RF_feature_importance_stability.csv`

## Consensus ranking
- `04_consensus_ranking/ML_consensus_ranking_all_expressed_TFs.csv`
- `04_consensus_ranking/ML_consensus_top50_TFs.csv`
- `04_consensus_ranking/model_rank_spearman_correlation.csv`

## Biological integration / next-step files
- `05_biological_integration/ML_ranking_with_expression_and_interaction_support.csv`
- `05_biological_integration/tolerance_eligible_TFs_ranked_by_ML.csv`
- `05_biological_integration/ML_shortlist_top5_each_family_PRE_PATHWAY.csv`
- `05_biological_integration/ML_provisional_top2_each_family_PRE_PATHWAY_NOT_FINAL.csv`

## Figures
- `06_figures/Fig01_ML_input_PCA.(png|pdf)`
- `06_figures/Fig02_nestedCV_balanced_accuracy.(png|pdf)`
- `06_figures/Fig03a_LR_repeated_OOF_confusion.(png|pdf)`
- `06_figures/Fig03b_SVM_repeated_OOF_confusion.(png|pdf)`
- `06_figures/Fig03c_RF_repeated_OOF_confusion.(png|pdf)`
- `06_figures/Fig04_top_consensus_TFs.(png|pdf)`
- `06_figures/Fig05_model_feature_agreement.(png|pdf)`
- `06_figures/Fig06_permutation_sanity_test.(png|pdf)`
- `06_figures/Fig07_pre_pathway_family_shortlist.(png|pdf)`

## Report tables
- `07_report_tables/Table_ML_nested_CV_performance_summary.csv`
- `07_report_tables/Table_permutation_sanity_summary.csv`
- `07_report_tables/Table_full_data_model_parameters_NOT_performance.csv`
- `07_report_tables/software_versions.csv`

## Models
- `08_models/LR_full_data_model.joblib`
- `08_models/SVM_full_data_model.joblib`
- `08_models/RF_full_data_model.joblib`

## Root summary/log
- `ML_RUN_SUMMARY.txt`
- `ml_pipeline.log`
