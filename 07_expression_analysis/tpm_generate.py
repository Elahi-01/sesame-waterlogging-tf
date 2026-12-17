import pandas as pd

# Count matrix
counts = pd.read_csv("combined_counts.csv")

# Gene lengths
lengths = pd.read_csv("gene_lengths_final.csv")

# Merge
df = counts.merge(lengths, on="Geneid")

# Length in kb
gene_length_kb = df["Final_Length"] / 1000

# TPM matrix
tpm = pd.DataFrame()
tpm["Geneid"] = df["Geneid"]

sample_cols = counts.columns[1:]

for sample in sample_cols:

    rpk = df[sample] / gene_length_kb

    scaling_factor = rpk.sum() / 1e6

    tpm[sample] = rpk / scaling_factor

# Save
tpm.to_csv("TPM_matrix.csv", index=False)

print("TPM_matrix.csv generated")
print(tpm.head())