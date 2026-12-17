INPUTS INCLUDED IN THIS PACKAGE

1) featurecounts/ : 12 raw gene-level featureCounts tables
2) metadata.csv : 12 sample annotations / groups
3) TF_master_table_gene_level.tsv : 283 non-redundant TF genes

Do not use TPM as DESeq2 input. The pipeline uses the raw integer featureCounts values.
If you replace the data, keep metadata Run IDs identical to the count-column headers in the featureCounts files.
