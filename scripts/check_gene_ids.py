import pandas as pd

file = "data/processed/liver_3m_18m_qc_counts.csv.gz"

# Read only the gene identifier column
genes = pd.read_csv(
    file,
    usecols=["gene"],
    keep_default_na=False
)["gene"]

# Check identifiers
print("Total gene rows:", len(genes))
print("Unique gene identifiers:", genes.nunique())
print("Duplicate identifiers:", genes.duplicated().sum())
print("Empty identifiers:", genes.str.strip().eq("").sum())

# Display duplicates if any exist
duplicates = genes[genes.duplicated(keep=False)]

if not duplicates.empty:
    print("\nDuplicated gene identifiers:")
    print(duplicates.unique()[:20])
