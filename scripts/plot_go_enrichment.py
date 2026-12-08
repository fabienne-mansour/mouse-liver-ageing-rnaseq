import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Load primary GO enrichment results
go = pd.read_csv(
    "results/enrichment/go_bp_lower_results.csv"
)

# Select significant GO terms
significant = go.loc[
    go["Adjusted P-value"] < 0.05
].copy()

# Sort and select up to 10 terms
significant = (
    significant
    .sort_values("Adjusted P-value")
    .head(10)
)

print("Significant GO terms:", len(significant))

# Simplify labels by removing GO identifiers
significant["label"] = (
    significant["Term"]
    .str.replace(
        r"\s*\(GO:\d+\)",
        "",
        regex=True
    )
)

# Calculate plotting values
significant["score"] = -np.log10(
    significant["Adjusted P-value"]
)

# Reverse order so the strongest term appears at the top
significant = significant.iloc[::-1]

# Create figure
fig, ax = plt.subplots(figsize=(11, 7))

bars = ax.barh(
    significant["label"],
    significant["score"],
    color="steelblue"
)

# Display the gene overlap beside each bar
for bar, overlap in zip(
    bars,
    significant["Overlap"]
):
    ax.text(
        bar.get_width() + 0.1,
        bar.get_y() + bar.get_height() / 2,
        overlap,
        va="center",
        fontsize=9
    )

# Show our significance threshold
ax.axvline(
    -np.log10(0.05),
    color="gray",
    linestyle="--",
    label="Adjusted p = 0.05"
)

ax.set_xlim(
    0,
    significant["score"].max() * 1.25
)

ax.set_xlabel("-log10(adjusted p-value)")
ax.set_title(
    "GO Biological Processes Enriched Among\n"
    "Genes Lower in Older Mouse Liver"
)

ax.legend()

plt.subplots_adjust(
    left=0.40,
    right=0.95,
    top=0.88,
    bottom=0.12
)

plt.savefig(
    "results/enrichment/go_lower_barplot.png",
    dpi=300
)

plt.close()

print("GO enrichment figure saved!")
