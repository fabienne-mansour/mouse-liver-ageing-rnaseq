import pandas as pd

# Load results from both models
primary = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_genes_only.csv",
    index_col="gene"
)

plate = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_plate.csv",
    index_col="gene"
)

# Select genes significant in both models
shared = (
    (primary["padj"] < 0.05)
    & (plate["padj"] < 0.05)
)

# Compare their estimated effects
comparison = pd.DataFrame({
    "primary_log2FC": primary.loc[
        shared, "log2FoldChange"
    ],
    "plate_log2FC": plate.loc[
        shared, "log2FoldChange"
    ]
})

# Check whether directions agree
same_direction = (
    comparison["primary_log2FC"]
    * comparison["plate_log2FC"]
) > 0

# Calculate the absolute change in effect size
comparison["absolute_change"] = (
    comparison["primary_log2FC"]
    - comparison["plate_log2FC"]
).abs()

print("Shared significant genes:", len(comparison))
print("Same direction:", same_direction.sum())
print("Opposite direction:", (~same_direction).sum())

print("\nMedian absolute log2FC change:")
print(comparison["absolute_change"].median().round(3))

print("\n10 genes with the largest changes:")
print(
    comparison.sort_values(
        "absolute_change",
        ascending=False
    ).head(10).round(3)
)

comparison.to_csv(
    "results/effect_size_agreement.csv"
)

print("\nComparison saved!")
