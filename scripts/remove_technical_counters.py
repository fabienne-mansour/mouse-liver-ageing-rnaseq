import pandas as pd

# Load the original QC-filtered sample matrix
counts = pd.read_csv(
    "data/processed/liver_3m_18m_qc_counts.csv.gz",
    index_col="gene"
)

# Identify special technical counters
is_technical = counts.index.str.startswith("__")

print("Technical rows found:")
print(counts.index[is_technical].tolist())

# Keep real gene rows only
genes = counts.loc[~is_technical]

# Reapply our predefined expression filter
keep = (genes >= 10).sum(axis=1) >= 3
filtered = genes.loc[keep]

# Validate the cleaned matrix
assert filtered.shape[1] == 11
assert not filtered.index.str.startswith("__").any()

# Save under a NEW filename
output_file = (
    "data/processed/"
    "liver_3m_18m_genes_only_filtered_counts.csv.gz"
)

filtered.to_csv(output_file, compression="gzip")

print("\nOriginal rows:", len(counts))
print("Technical rows removed:", is_technical.sum())
print("Real gene rows before filtering:", len(genes))
print("Real genes after filtering:", len(filtered))
print("Samples:", filtered.shape[1])
print("\nClean count matrix saved!")
