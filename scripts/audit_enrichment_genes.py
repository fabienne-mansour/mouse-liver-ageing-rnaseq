from pathlib import Path
import gseapy as gp

folder = Path("results/enrichment")

def load_genes(filename):
    return (folder / filename).read_text().splitlines()

# Read our gene lists
background = load_genes("tested_genes_background.txt")
up = load_genes("upregulated_genes.txt")
down = load_genes("downregulated_genes.txt")

# Download the same mouse pathway library
gene_sets = gp.get_library(
    name="GO_Biological_Process_2026",
    organism="Mouse"
)

# Standardise pathway symbols for matching
annotated = {
    gene.upper()
    for genes in gene_sets.values()
    for gene in genes
}

# Check each gene list
for name, genes in [
    ("Background", background),
    ("Higher in older mice", up),
    ("Lower in older mice", down)
]:
    uppercase = [gene.upper() for gene in genes]

    matches = sum(
        gene in annotated
        for gene in uppercase
    )

    duplicates = len(uppercase) - len(set(uppercase))

    print(f"\n{name}:")
    print("Total genes:", len(genes))
    print("Matched to GO library:", matches)
    print("Matches after uppercasing:", f"{matches / len(genes):.1%}")
    print("Uppercase identifier collisions:", duplicates)

# Check our five priority genes
print("\nPriority gene annotation check:")

for gene in ["Ighm", "Jchain", "Igkc", "Ugt2b38", "Dio1"]:
    print(gene, ":", gene.upper() in annotated)
