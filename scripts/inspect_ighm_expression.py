import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Load counts from all gene rows, before expression filtering
counts = pd.read_csv(
    "data/processed/liver_3m_18m_qc_counts.csv.gz",
    index_col="gene"
)

# Remove technical counting categories
counts = counts.loc[
    ~counts.index.str.startswith("__")
]

# Load our design table
design = pd.read_csv(
    "data/processed/liver_deseq2_design.csv",
    index_col="Sample name"
)

design = design.loc[counts.columns]

# Select the gene
gene = "Ighm"

# Calculate gene-only CPM
library_sizes = counts.sum(axis=0)

cpm = counts.loc[gene] / library_sizes * 1_000_000

# Log-transform values for easier visualisation
log_cpm = np.log2(cpm + 1)

# Print the actual values
summary = design[["age_group", "sex"]].copy()
summary["raw_counts"] = counts.loc[gene]
summary["CPM"] = cpm
summary["log2_CPM_plus_1"] = log_cpm

print(summary.round(2))

# Plot individual samples
fig, ax = plt.subplots(figsize=(9, 6))

for sex, marker, color, label in [
    ("f", "o", "tab:blue", "Female"),
    ("m", "^", "tab:orange", "Male")
]:
    samples = design.index[design["sex"] == sex]

    x = [
        (0 if design.loc[s, "age_group"] == "young" else 1)
        + (-0.13 if sex == "f" else 0.13)
        for s in samples
    ]

    y = log_cpm.loc[samples]

    ax.scatter(
        x, y,
        marker=marker,
        color=color,
        s=90,
        label=label
    )

    for xpos, sample in zip(x, samples):
        ax.annotate(
            sample.split("_")[0],
            (xpos, log_cpm.loc[sample]),
            xytext=(5, 5),
            textcoords="offset points"
        )

ax.set_xticks([0, 1])
ax.set_xticklabels(["3 months", "18 months"])

ax.set_xlim(-0.5, 1.5)
ax.set_ylabel("log2(CPM + 1)")
ax.set_title("Ighm Expression Across Individual Mouse Liver Samples")

ax.legend()
ax.grid(axis="y", alpha=0.25)

plt.tight_layout()

plt.savefig("results/ighm_individual_samples.png", dpi=300)
plt.close()

print("\nIghm expression figure saved!")
