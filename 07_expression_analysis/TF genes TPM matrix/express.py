import pandas as pd

tpm = pd.read_csv("TPM_matrix.csv")

tf = pd.read_csv(
    "TF_gene_structure_table.tsv",
    sep="\t"
)

tf_matrix = tpm[
    tpm["Geneid"].isin(tf["Gene_ID"])
]

tf_matrix.to_csv(
    "TF_expression_matrix.csv",
    index=False
)

print(tf_matrix.shape)