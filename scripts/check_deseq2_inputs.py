import pandas as pd

# Load our QC-filtered data
counts = pd.read_csv(
    "data/processed/liver_3m_18m_qc_counts.csv.gz",
    index_col="gene"
)

metadata = pd.read_csv(
    "data/processed/liver_3m_18m_qc_metadata.csv"
).set_index("Sample name")

# Transpose: samples become rows
counts = counts.T

# Check sample matching
assert counts.index.is_unique
assert counts.columns.is_unique
assert set(counts.index) == set(metadata.index)

# Align metadata with count rows
metadata = metadata.loc[counts.index]

# Check count quality
assert not counts.isna().any().any()
assert (counts.to_numpy() >= 0).all()
assert all(
    pd.api.types.is_integer_dtype(dtype)
    for dtype in counts.dtypes
)

print("Number of samples:", counts.shape[0])
print("Number of genes:", counts.shape[1])
print("Metadata matches:", counts.index.equals(metadata.index))

print("\nSamples by age and sex:")
print(pd.crosstab(
    metadata["characteristics: age"],
    metadata["characteristics: sex"]
))

print("\nData format checks passed!")
