import pandas as pd

# Load the filtered count matrix
counts = pd.read_csv(
    "data/processed/liver_3m_18m_genes_only_filtered_counts.csv.gz",
    index_col="gene"
)

# Load sample metadata
metadata = pd.read_csv(
    "data/processed/liver_3m_18m_qc_metadata.csv"
).set_index("Sample name")

# Match the sample order in the count matrix
metadata = metadata.loc[counts.columns]

# Create our statistical design table
design = pd.DataFrame(index=metadata.index)

design["age_group"] = metadata[
    "characteristics: age"
].astype(int).map({
    3: "young",
    18: "old"
})

design["sex"] = metadata["characteristics: sex"]

# Keep plate and specimen information for auditing
design["plate"] = metadata.index.to_series().str.extract(
    r"_Plate(\d+)_", expand=False
)

design["source_name"] = metadata["source name"]
design["BioSample"] = metadata["BioSample"]

# Check for missing information
assert not design.isna().any().any()

# Save
design.to_csv(
    "data/processed/liver_deseq2_design.csv"
)

print(design.to_string())

print("\nAge and sex distribution:")
print(pd.crosstab(design["age_group"], design["sex"]))

print("\nDesign table saved successfully!")
