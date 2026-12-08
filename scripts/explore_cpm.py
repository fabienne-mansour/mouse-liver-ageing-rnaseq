import pandas as pd

# Load our 11-sample gene-count matrix
counts = pd.read_csv(
    "data/processed/liver_3m_18m_qc_counts.csv.gz",
    index_col="gene"
)

# Calculate total gene counts per sample
library_sizes = counts.sum(axis=0)

# Calculate counts per million
cpm = counts.div(library_sizes, axis=1) * 1_000_000

# Select a gene we inspected previously
gene = "0610005C13Rik"

# Compare raw counts with normalised counts
comparison = pd.DataFrame({
    "raw_counts": counts.loc[gene],
    "CPM": cpm.loc[gene]
})

print(comparison.round(2))

# Save our result
comparison.to_csv("results/example_gene_cpm.csv")

print("\nCPM comparison saved!")
