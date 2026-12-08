import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Load primary DE results
primary = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_genes_only.csv",
    index_col="gene"
)

# Load genes significant in both models
shared = pd.read_csv(
    "results/genes_significant_in_both_models.csv"
)

shared_genes = shared["gene"].tolist()

# Select top 20 shared genes by adjusted p-value in primary model
top20 = (
    primary.loc[shared_genes]
    .sort_values("padj")
    .head(20)
    .index
    .tolist()
)

print("Top 20 genes:")
for gene in top20:
    print(gene)

# Load counts
counts = pd.read_csv(
    "data/processed/liver_3m_18m_qc_counts.csv.gz",
    index_col="gene"
)

# Remove technical rows
counts = counts.loc[~counts.index.str.startswith("__")]

# Load metadata / design table
design = pd.read_csv(
    "data/processed/liver_deseq2_design.csv",
    index_col="Sample name"
)

# Match sample order
design = design.loc[counts.columns]

# Order samples by age then sex
sample_order = (
    design.sort_values(["age_group", "sex"])
    .index
    .tolist()
)

counts = counts[sample_order]
design = design.loc[sample_order]

# Gene-only library sizes
library_sizes = counts.sum(axis=0)

# CPM and log transform
cpm = counts.div(library_sizes, axis=1) * 1_000_000
log_cpm = np.log2(cpm + 1)

# Subset top genes
heatmap_data = log_cpm.loc[top20]

# Z-score by gene (row)
heatmap_z = heatmap_data.sub(
    heatmap_data.mean(axis=1), axis=0
).div(
    heatmap_data.std(axis=1), axis=0
)

# Plot
fig, ax = plt.subplots(figsize=(10, 8))
im = ax.imshow(
    heatmap_z.values,
    aspect="auto",
    cmap="coolwarm"
)

# Axis labels
sample_labels = []
for s in sample_order:
    age = design.loc[s, "age_group"]
    sex = design.loc[s, "sex"]
    short = s.split("_")[0]
    sample_labels.append(f"{short}\n{age[0]}-{sex}")

ax.set_xticks(range(len(sample_order)))
ax.set_xticklabels(sample_labels, rotation=45, ha="right")

ax.set_yticks(range(len(top20)))
ax.set_yticklabels(top20)

ax.set_title("Top 20 Shared Differentially Expressed Genes\nMouse Liver Ageing")
ax.set_xlabel("Samples")
ax.set_ylabel("Genes")

# Add line between young and old samples
old_count = (design["age_group"] == "old").sum()
ax.axvline(old_count - 0.5, color="black", linewidth=1.5)

# Colorbar
cbar = plt.colorbar(im, ax=ax)
cbar.set_label("Row z-score of log2(CPM + 1)")

plt.tight_layout()
plt.savefig("results/heatmap_top20_shared.png", dpi=300)
plt.close()

print("\nHeatmap saved!")
