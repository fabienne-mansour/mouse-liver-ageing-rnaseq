import pandas as pd
import gseapy as gp
from pathlib import Path

output = Path("results/enrichment")

# Load plate-adjusted differential-expression results
de = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_plate.csv",
    index_col="gene"
)

# Keep genes with valid statistical results
de = de.dropna(
    subset=["padj", "log2FoldChange"]
)

# Select genes significantly lower in older mice
lower = set(
    de.index[
        (de["padj"] < 0.05)
        & (de["log2FoldChange"] < 0)
    ].str.upper()
)

# Retrieve the same GO library as our primary analysis
library = gp.get_library(
    name="GO_Biological_Process_2026",
    organism="Mouse"
)

gene_sets = {
    term: {gene.upper() for gene in genes}
    for term, genes in library.items()
}

# Construct the annotated, tested gene background
annotated = set().union(*gene_sets.values())

background = set(de.index.str.upper()) & annotated

lower = lower & background

# Apply the same GO term-size filter
gene_sets = {
    term: sorted(genes & background)
    for term, genes in gene_sets.items()
    if 10 <= len(genes & background) <= 500
}

print("Annotated background:", len(background))
print("Lower-expression genes matched:", len(lower))
print("GO terms tested:", len(gene_sets))

# Run enrichment
enrichment = gp.enrich(
    gene_list=sorted(lower),
    gene_sets=gene_sets,
    background=sorted(background),
    outdir=None,
    verbose=False
)

results = enrichment.results.sort_values(
    "Adjusted P-value"
)

results.to_csv(
    output / "go_bp_lower_plate_adjusted.csv",
    index=False
)

# Count significant terms
significant = (
    results["Adjusted P-value"] < 0.05
).sum()

print("\nSignificant GO terms:", significant)

# Find our pathway of interest
beta = results[
    results["Term"].str.contains(
        "GO:0006635",
        regex=False
    )
]

print("\nFatty-acid beta-oxidation enrichment:")
print(
    beta[
        ["Term", "Overlap", "Adjusted P-value"]
    ].to_string(index=False)
)

print("\nPlate-adjusted GO results saved!")
