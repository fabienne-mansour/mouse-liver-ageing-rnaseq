import pandas as pd

# Nine genes contributing to GO enrichment
genes = pd.read_csv(
    "results/enrichment/beta_oxidation_genes.csv",
    index_col="gene"
)

# Results from our plate-adjusted model
plate = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_plate.csv",
    index_col="gene"
)

# Compare the same nine genes
comparison = pd.DataFrame({
    "primary_log2FC": genes["log2FoldChange"],
    "plate_log2FC": plate.loc[
        genes.index, "log2FoldChange"
    ],
    "primary_padj": genes["padj"],
    "plate_padj": plate.loc[
        genes.index, "padj"
    ]
})

# Check whether expression changes agree in direction
comparison["same_direction"] = (
    comparison["primary_log2FC"]
    * comparison["plate_log2FC"]
) > 0

# Check significance after plate adjustment
comparison["plate_significant"] = (
    comparison["plate_padj"] < 0.05
)

print("Genes examined:", len(comparison))
print(
    "Same direction:",
    comparison["same_direction"].sum()
)
print(
    "Still significant after plate adjustment:",
    comparison["plate_significant"].sum()
)

print("\nGene-level comparison:")
print(
    comparison.to_string(
        float_format=lambda x: f"{x:.3g}"
    )
)

comparison.to_csv(
    "results/enrichment/beta_oxidation_plate_sensitivity.csv"
)

print("\nComparison saved!")
