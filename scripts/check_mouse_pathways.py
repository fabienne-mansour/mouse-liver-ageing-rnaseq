import gseapy as gp
from pathlib import Path

# Find available mouse Gene Ontology libraries
libraries = gp.get_library_name(organism="Mouse")

candidates = sorted([
    name for name in libraries
    if "GO_Biological_Process" in name
])

print("Available mouse GO Biological Process libraries:")
print(candidates)

if not candidates:
    raise RuntimeError("No matching mouse GO library found")

# Select the most recent named version
library = candidates[-1]

print("\nSelected library:", library)

# Download biological-process gene sets
gene_sets = gp.get_library(
    name=library,
    organism="Mouse"
)

print("Number of biological-process terms:", len(gene_sets))

# Load our tested gene background
background = set(
    Path(
        "results/enrichment/tested_genes_background.txt"
    ).read_text().splitlines()
)

# Collect all genes appearing in the pathway library
annotated = {
    gene
    for genes in gene_sets.values()
    for gene in genes
}

# Check symbol matching
exact_overlap = len(background & annotated)

uppercase_overlap = len(
    {gene.upper() for gene in background}
    & {gene.upper() for gene in annotated}
)

print("\nBackground genes:", len(background))
print("Exact symbol matches:", exact_overlap)
print("Matches ignoring letter case:", uppercase_overlap)
print("Ighm in library:", "Ighm" in annotated)
print("IGHM in library:", "IGHM" in annotated)
