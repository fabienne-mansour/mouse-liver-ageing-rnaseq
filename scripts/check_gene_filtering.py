import pandas as pd

# Load our 11-sample gene-count matrix
counts = pd.read_csv(
    "data/processed/liver_3m_18m_qc_counts.csv.gz",
    index_col="gene"
)

# Count genes with zero expression across all samples
all_zero = (counts.sum(axis=1) == 0)

# Proposed filtering rule:
# At least 10 counts in at least 3 samples
keep = (counts >= 10).sum(axis=1) >= 3

print("Total genes:", len(counts))
print("All-zero genes:", all_zero.sum())
print("Genes passing filtering:", keep.sum())
print("Genes removed:", (~keep).sum())
