import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Load our corrected primary-model results
results = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_genes_only.csv",
    index_col="gene"
)

# Remove rows with missing values
results = results.dropna(
    subset=["log2FoldChange", "padj"]
).copy()

# Calculate the vertical axis
results["minus_log10_padj"] = -np.log10(
    results["padj"].clip(lower=1e-300)
)

# Classify genes using two descriptive thresholds
up = (
    (results["padj"] < 0.05)
    & (results["log2FoldChange"] >= 1)
)

down = (
    (results["padj"] < 0.05)
    & (results["log2FoldChange"] <= -1)
)

other = ~(up | down)

fig, ax = plt.subplots(figsize=(10, 7))

for mask, color, label in [
    (other, "lightgray", "Other genes"),
    (up, "tab:blue", "Higher in older mice"),
    (down, "tab:orange", "Lower in older mice")
]:
    ax.scatter(
        results.loc[mask, "log2FoldChange"],
        results.loc[mask, "minus_log10_padj"],
        color=color,
        s=12,
        alpha=0.7,
        label=label
    )

# Reference thresholds
ax.axhline(-np.log10(0.05), linestyle="--", color="gray")
ax.axvline(-1, linestyle="--", color="gray")
ax.axvline(1, linestyle="--", color="gray")

# Label selected genes
for gene in ["Ighm", "Jchain", "Igkc", "Ugt2b38", "Dio1"]:
    ax.annotate(
        gene,
        (
            results.loc[gene, "log2FoldChange"],
            results.loc[gene, "minus_log10_padj"]
        ),
        xytext=(5, 5),
        textcoords="offset points",
        fontsize=9
    )

ax.set_xlabel("log2 fold change (old vs young)")
ax.set_ylabel("-log10(adjusted p-value)")
ax.set_title("Mouse Liver Ageing — Differential Expression")
ax.legend()

plt.tight_layout()
plt.savefig("results/volcano_primary.png", dpi=300)
plt.close()

print("Genes higher in older mice (padj < 0.05, log2FC >= 1):", up.sum())
print("Genes lower in older mice (padj < 0.05, log2FC <= -1):", down.sum())
print("Volcano plot saved!")
