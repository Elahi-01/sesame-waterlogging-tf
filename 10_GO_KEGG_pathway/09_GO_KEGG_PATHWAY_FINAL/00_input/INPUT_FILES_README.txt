Inputs are already included. Do NOT replace them unless you intentionally rerun upstream analyses.

1) WT_DESeq2_all_results.csv
   Final tolerant-genotype waterlogging DESeq2/PyDESeq2 results.

2) WS_DESeq2_all_results.csv
   Final sensitive-genotype waterlogging results.

3) genotype_treatment_interaction_all_results.csv
   Final difference-of-differences interaction analysis.

4) all_samples_VST_counts.csv
   Final 20,861-gene x 12-sample VST matrix used for candidate co-expression.

5) metadata.csv
   Sample groups.

6) ML_ranking_with_expression_and_interaction_support.csv
   Final hybrid ML ranking with expression support.

7) candidate_TFs_used_for_marker_support.csv
   17 pre-pathway candidate TFs (top-5/family + interaction rescue candidates).

8) candidate_marker_support_summary.csv
   Final marker support summary from the previous step.

9) candidate_by_marker_group_support_summary.csv
   Marker-group-specific evidence.

INTERNET IS REQUIRED on the first full run because the script downloads fresh:
- Sesamum indicum GO annotations from UniProtKB REST (Taxonomy 4182)
- Sesamum indicum KEGG pathway links/names from KEGG REST (organism code sind)

Downloaded annotation files are cached in 02_annotation_cache/ and reused on later runs.
