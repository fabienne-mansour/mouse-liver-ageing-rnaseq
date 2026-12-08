import pandas as pd
from pathlib import Path

# Load corrected primary differential-expression results
results = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_genes_only.csv",
    index_col="gene"
)

# Retain genes with valid statistical results
tested = results.dropna(
    subset=["padj", "log2FoldChange"]
)

# Genes significant at FDR < 0.05
significant = tested[tested["padj"] < 0.05]

# Separate by direction
up = significant[
    significant["log2FoldChange"] > 0
]

down = significant[
    significant["log2FoldChange"] < 0
]

# Create an output folder
output = Path("results/enrichment")
output.mkdir(parents=True, exist_ok=True)

# Save one gene identifier per line
lists = {
    "upregulated_genes.txt": up.index,
    "downregulated_genes.txt": down.index,
    "all_significant_genes.txt": significant.index,
    "tested_genes_background.txt": tested.index
}

for filename, genes in lists.items():
    (output / filename).write_text(
        "\n".join(genes) + "\n"
    )

# Display summary
print("Genes in background:", len(tested))
print("All significant genes:", len(significant))
print("Higher in older mice:", len(up))
print("Lower in older mice:", len(down))

print("\nGene lists saved in results/enrichment/")
