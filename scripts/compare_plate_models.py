import pandas as pd

# Load primary model results
primary = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_genes_only.csv",
    index_col="gene"
)

# Load plate-adjusted model results
plate = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_plate.csv",
    index_col="gene"
)

# Make sure both analyses tested the same genes
assert set(primary.index) == set(plate.index)

# Identify significant genes in each model
primary_sig = set(
    primary.index[primary["padj"] < 0.05]
)

plate_sig = set(
    plate.index[plate["padj"] < 0.05]
)

# Compare the gene sets
both = primary_sig & plate_sig
primary_only = primary_sig - plate_sig
plate_only = plate_sig - primary_sig

print("Significant in primary model:", len(primary_sig))
print("Significant in plate model:", len(plate_sig))

print("\nSignificant in BOTH models:", len(both))
print("Significant only in primary model:", len(primary_only))
print("Significant only in plate model:", len(plate_only))

# Compare effect sizes across all genes
comparison = pd.DataFrame({
    "primary_log2FC": primary["log2FoldChange"],
    "plate_log2FC": plate["log2FoldChange"]
})

correlation = comparison.corr().iloc[0, 1]

print("\nCorrelation of log2 fold changes:")
print(round(correlation, 3))

# Save genes significant in both models
pd.DataFrame({
    "gene": sorted(both)
}).to_csv(
    "results/genes_significant_in_both_models.csv",
    index=False
)

print("\nShared significant gene list saved!")
