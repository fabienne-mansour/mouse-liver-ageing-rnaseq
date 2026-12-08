import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

# Load gene counts and metadata
counts = pd.read_csv(
    "data/processed/liver_3m_18m_qc_counts.csv.gz",
    index_col="gene"
)

# Remove technical counters before calculating library sizes
counts = counts.loc[
    ~counts.index.str.startswith("__")
]

metadata = pd.read_csv(
    "data/processed/liver_3m_18m_qc_metadata.csv"
).set_index("Sample name")

# Match metadata order to count columns
metadata = metadata.loc[counts.columns]

# Filter genes with very low counts
keep = (counts >= 10).sum(axis=1) >= 3
filtered = counts.loc[keep]

print("Genes retained:", len(filtered))

# Calculate CPM using original library sizes
library_sizes = counts.sum(axis=0)
cpm = filtered.div(library_sizes, axis=1) * 1_000_000

# Log transformation
log_cpm = np.log2(cpm + 1)

# PCA needs samples as rows, genes as columns
X = log_cpm.T

# Select 500 most variable genes
top_genes = X.var(axis=0).nlargest(500).index
X = X[top_genes]

# Run PCA
pca = PCA(n_components=2)
coordinates = pca.fit_transform(X)

# Create figure
fig, ax = plt.subplots(figsize=(9, 6))

for age in ["3", "18"]:
    mask = (
        metadata["characteristics: age"].astype(str)
        == age
    )

    ax.scatter(
        coordinates[mask, 0],
        coordinates[mask, 1],
        label=f"{age} months",
        s=80
    )

# Add sample labels
for i, name in enumerate(metadata.index):
    ax.annotate(
        name.split("_")[0],
        coordinates[i],
        xytext=(5, 5),
        textcoords="offset points"
    )

ax.set_xlabel(
    f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)"
)
ax.set_ylabel(
    f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)"
)

ax.set_title("Exploratory PCA — Mouse Liver RNA-seq")
ax.legend()
plt.tight_layout()

plt.savefig("results/pca_final_gene_only.png", dpi=300)

print("PCA figure saved!")
