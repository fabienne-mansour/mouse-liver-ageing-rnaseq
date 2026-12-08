import pandas as pd

# Load lower-expression GO enrichment results
go = pd.read_csv(
    "results/enrichment/go_bp_lower_results.csv"
)

# Find the fatty acid beta-oxidation term
term = go.loc[
    go["Term"].str.contains("GO:0006635", regex=False)
].iloc[0]

print("GO term:", term["Term"])
print("Overlap:", term["Overlap"])
print("Adjusted p-value:", term["Adjusted P-value"])

# Extract the contributing genes
genes = [
    gene.strip()
    for gene in term["Genes"].split(";")
]

# Load our corrected differential-expression results
de = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_genes_only.csv",
    index_col="gene"
)

# Match uppercase GO symbols to original mouse symbols
symbol_map = {
    gene.upper(): gene
    for gene in de.index
}

original_names = [
    symbol_map[gene.upper()]
    for gene in genes
    if gene.upper() in symbol_map
]

# Extract their age-associated expression changes
comparison = de.loc[
    original_names,
    ["log2FoldChange", "padj"]
].sort_values("log2FoldChange")

print("\nGenes contributing to enrichment:")
print(comparison.round(4).to_string())

# Save the table
comparison.to_csv(
    "results/enrichment/beta_oxidation_genes.csv"
)

print("\nGene table saved!")
