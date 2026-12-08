from pathlib import Path
import pandas as pd
import gseapy as gp

folder = Path("results/enrichment")

def load_genes(filename):
    return {
        gene.upper()
        for gene in (folder / filename).read_text().splitlines()
    }

# Load our RNA-seq gene lists
background_all = load_genes("tested_genes_background.txt")
up_all = load_genes("upregulated_genes.txt")
down_all = load_genes("downregulated_genes.txt")

# Download mouse GO Biological Process annotations
library = gp.get_library(
    name="GO_Biological_Process_2026",
    organism="Mouse"
)

# Standardise GO gene symbols
gene_sets = {
    term: {gene.upper() for gene in genes}
    for term, genes in library.items()
}

# Restrict the background to annotated, tested genes
annotated = set().union(*gene_sets.values())
background = background_all & annotated

up = up_all & background
down = down_all & background

# Keep GO terms containing 10–500 tested background genes
gene_sets = {
    term: sorted(genes & background)
    for term, genes in gene_sets.items()
    if 10 <= len(genes & background) <= 500
}

print("Annotated background:", len(background))
print("Higher-expression genes matched:", len(up))
print("Lower-expression genes matched:", len(down))
print("GO terms tested:", len(gene_sets))

# Save a snapshot of the gene sets used
with open(folder / "go_bp_2026_tested.gmt", "w") as file:
    for term, genes in sorted(gene_sets.items()):
        file.write(
            term + "\tGO_BP_2026\t" + "\t".join(genes) + "\n"
        )

# Run two separate over-representation analyses
for label, genes in [
    ("higher", up),
    ("lower", down)
]:
    enrichment = gp.enrich(
        gene_list=sorted(genes),
        gene_sets=gene_sets,
        background=sorted(background),
        outdir=None,
        verbose=False
    )

    results = enrichment.results

    if results is None or results.empty:
        print(f"\n{label}: No overlapping GO terms found")
        continue

    results = results.sort_values("Adjusted P-value")

    results.to_csv(
        folder / f"go_bp_{label}_results.csv",
        index=False
    )

    significant = results[
        results["Adjusted P-value"] < 0.05
    ]

    print(f"\n{label.upper()} in older mice:")
    print("Significant GO terms:", len(significant))

    print("\nTop 5 terms:")
    print(
        results[
            ["Term", "Overlap", "Adjusted P-value"]
        ].head(5).to_string(index=False)
    )

print("\nGO enrichment analysis complete!")
