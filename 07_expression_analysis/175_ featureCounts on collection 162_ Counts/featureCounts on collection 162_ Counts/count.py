import pandas as pd
import glob
import os
from functools import reduce

# সব .tabular file খুঁজে বের করবে
files = sorted(glob.glob("*.tabular"))

print(f"Found {len(files)} files")

dfs = []

for file in files:
    # file read
    df = pd.read_csv(file, sep="\t")

    # প্রথম 2টি column রাখবো
    df = df.iloc[:, :2]

    # sample name file name থেকে নিবো
    sample_name = os.path.splitext(os.path.basename(file))[0]

    # rename columns
    df.columns = ["Geneid", sample_name]

    dfs.append(df)

    print(f"Loaded: {sample_name}")

# Geneid এর উপর merge
merged_df = reduce(
    lambda left, right: pd.merge(
        left,
        right,
        on="Geneid",
        how="outer"
    ),
    dfs
)

# Missing value -> 0
merged_df = merged_df.fillna(0)

# Count columns integer
for col in merged_df.columns[1:]:
    merged_df[col] = merged_df[col].astype(int)

# Save
merged_df.to_csv("combined_counts.csv", index=False)

print("\nSaved: combined_counts.csv")
print("Shape:", merged_df.shape)
print("\nFirst 10 rows:")
print(merged_df.head(10))