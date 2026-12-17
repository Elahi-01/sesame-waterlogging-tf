# Final integration method note

The final candidate-selection stage integrates five evidence modules on a 0–1 scale: tolerant-genotype expression evidence, genotype-by-treatment interaction support, ML consensus, marker-gene co-expression support, and curated GO/KEGG support. All candidates originate from the previously domain-validated TF set, so domain validation is recorded but not numerically weighted because it is invariant across candidates.

Expression scoring favors WT-specific genes, then common genes with a stronger same-direction WT response, while retaining WT effect magnitude and significance. Interaction scoring emphasizes FDR < 0.05 and additionally uses effect magnitude and FDR strength. ML uses the existing hybrid consensus score. Marker scoring combines robust global edge fraction, stricter WT-supported edge fraction, and marker-group coverage.

GO/KEGG relevance is recalculated from significant (BH-FDR < 0.05) candidate-associated enrichment terms using a fixed keyword list relevant to waterlogging/hypoxia, hormone signaling, redox/ROS, stress/defense, MAPK, phenylpropanoid, water transport, glycolysis/pyruvate and fermentation. The earlier automatic stress-theme labels are deliberately not used for final scoring. Duplicate term IDs across positive/negative/all associated gene sets are counted once per candidate.

To reduce dependence on a single arbitrary weighting vector, three prespecified weight profiles are calculated and the final consensus integration score is their mean. Candidates are ranked within TF family, and the top two bZIP, top two WRKY and top two ERF/AP2 candidates are retained. Selection stability reports how many weighting profiles independently place each candidate in the family top two.

This score is a prioritization heuristic rather than a probability, causal regulatory inference, or experimental validation.
