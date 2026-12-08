import pandas as pd
from collections import Counter

# Load our primary enrichment results
go = pd.read_csv(
    "results/enrichment/go_bp_lower_results.csv"
)

# Keep statistically significant GO terms
significant = go[
    go["Adjusted P-value"] < 0.05
].copy()

# Select lipid-related terms
lipid = significant[
    significant["Term"].str.contains(
        "Fatty Acid|Monocarboxylic",
        case=False,
        regex=True
    )
]

# Count how often each gene contributes
gene_counts = Counter()

for genes in lipid["Genes"]:
    gene_list = genes.split(";")
    gene_counts.update(gene_list)

# Identify genes appearing in multiple GO terms
repeated = {
    gene: count
    for gene, count in gene_counts.items()
    if count >= 2
}

print("All significant GO terms:", len(significant))
print("Lipid-related GO terms:", len(lipid))
print("Unique genes across lipid terms:", len(gene_counts))
print("Genes appearing in 2 or more terms:", len(repeated))

print("\nMost frequently shared genes:")

for gene, count in sorted(
    repeated.items(),
    key=lambda item: (-item[1], item[0])
):
    print(gene, ":", count, "GO terms")

# Save the results
pd.DataFrame(
    gene_counts.items(),
    columns=["gene", "number_of_GO_terms"]
).sort_values(
    "number_of_GO_terms",
    ascending=False
).to_csv(
    "results/enrichment/go_lipid_gene_overlap.csv",
    index=False
)

print("\nGO overlap analysis saved!")
