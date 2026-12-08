import pandas as pd

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# 1. Load filtered, unnormalised integer counts
counts = pd.read_csv(
    "data/processed/liver_3m_18m_genes_only_filtered_counts.csv.gz",
    index_col="gene"
).T

assert not counts.columns.str.startswith("__").any()

# 2. Load our prepared design table
metadata = pd.read_csv(
    "data/processed/liver_deseq2_design.csv",
    index_col="Sample name"
)

# 3. Match sample order
metadata = metadata.loc[counts.index, ["sex", "age_group"]].copy()

# 4. Specify category order
metadata["sex"] = pd.Categorical(
    metadata["sex"],
    categories=["f", "m"]
)

metadata["age_group"] = pd.Categorical(
    metadata["age_group"],
    categories=["young", "old"]
)

assert not metadata.isna().any().any()

print("Samples:", counts.shape[0])
print("Genes:", counts.shape[1])
print("\nStatistical model: ~ sex + age_group")
print("Age comparison: old versus young")

# 5. Create the PyDESeq2 dataset
dds = DeseqDataSet(
    counts=counts,
    metadata=metadata,
    design="~ sex + age_group",
    n_cpus=2
)

# 6. Fit the statistical model
dds.deseq2()

from scipy.stats import f

# Cook's distances: rows are samples, columns are genes
cooks = pd.DataFrame(
    dds.layers["cooks"],
    index=dds.obs_names,
    columns=dds.var_names
)

# Calculate a conventional reference cutoff
n_samples = dds.n_obs
n_parameters = dds.obsm["design_matrix"].shape[1]

cutoff = f.ppf(
    0.99,
    n_parameters,
    n_samples - n_parameters
)

print(f"\nCook's distance reference cutoff: {cutoff:.2f}")

# Inspect our five priority genes
genes = ["Ighm", "Jchain", "Igkc", "Ugt2b38", "Dio1"]

for gene in genes:
    values = cooks[gene]

    sample = values.idxmax()
    maximum = values.max()

    print(
        f"{gene}: maximum={maximum:.3f}, "
        f"sample={sample}, "
        f"above cutoff={maximum > cutoff}"
    )
# 7. Test old versus young, adjusting for sex
stats = DeseqStats(
    dds,
    contrast=["age_group", "old", "young"],
    n_cpus=2
)

stats.summary()

# 8. Save the complete results
results = stats.results_df

results.to_csv(
    "results/deseq2_old_vs_young_adjusted_sex_genes_only.csv"
)

# 9. Print a first summary
significant = (results["padj"] < 0.05).sum()

print("\nGenes tested:", len(results))
print("Genes with adjusted p-value < 0.05:", significant)

print("\nTop 10 genes by adjusted p-value:")
print(
    results.sort_values("padj")[
        ["baseMean", "log2FoldChange", "pvalue", "padj"]
    ].head(10)
)

print("\nDifferential-expression results saved!")
