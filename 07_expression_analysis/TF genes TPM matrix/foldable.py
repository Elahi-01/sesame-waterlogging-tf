import pandas as pd
import numpy as np

df = pd.read_csv("TF_expression_matrix.csv")

df["WT_Control"] = df[
    ["SRR8480965","SRR8480966","SRR8480967"]
].mean(axis=1)

df["WT_Waterlogging"] = df[
    ["SRR8506448","SRR8506449","SRR8506450"]
].mean(axis=1)

df["WS_Control"] = df[
    ["SRR8490168","SRR8490169","SRR8490170"]
].mean(axis=1)

df["WS_Waterlogging"] = df[
    ["SRR8506482","SRR8506484","SRR8506485"]
].mean(axis=1)

df["FC_WT"] = (
    (df["WT_Waterlogging"] + 1)
    /
    (df["WT_Control"] + 1)
)

df["FC_WS"] = (
    (df["WS_Waterlogging"] + 1)
    /
    (df["WS_Control"] + 1)
)

df["log2FC_WT"] = np.log2(df["FC_WT"])
df["log2FC_WS"] = np.log2(df["FC_WS"])

df.to_csv(
    "TF_foldchange_table.csv",
    index=False
)

responsive = df[
    (
        (df["FC_WT"] >= 2)
        |
        (df["FC_WS"] >= 2)
    )
]

responsive.to_csv(
    "Responsive_TF_gene_table.csv",
    index=False
)