import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# Load our corrected full-analysis results
full_results = pd.read_csv(
    "results/deseq2_old_vs_young_adjusted_sex_genes_only.csv",
    index_col="gene"
)

# Load gene-only counts
counts = pd.read_csv(
    "data/processed/liver_3m_18m_genes_only_filtered_counts.csv.gz",
    index_col="gene"
).T

# Load design metadata
metadata = pd.read_csv(
    "data/processed/liver_deseq2_design.csv",
    index_col="Sample name"
)

# Temporarily exclude the lower-depth sample
sample_to_exclude = "C15_384Bulk_Plate2_S63"

counts = counts.drop(index=sample_to_exclude)

# Align metadata with remaining samples
metadata = metadata.loc[
    counts.index, ["sex", "age_group"]
].copy()

metadata["sex"] = pd.Categorical(
    metadata["sex"],
    categories=["f", "m"]
)

metadata["age_group"] = pd.Categorical(
    metadata["age_group"],
    categories=["young", "old"]
)

print("Samples remaining:", len(counts))
print("Genes:", counts.shape[1])

# Refit our original statistical model
dds = DeseqDataSet(
    counts=counts,
    metadata=metadata,
    design="~ sex + age_group",
    n_cpus=2
)

dds.deseq2()

stats = DeseqStats(
    dds,
    contrast=["age_group", "old", "young"],
    n_cpus=2
)

stats.summary()

new_results = stats.results_df

# Compare five genes of biological interest
genes = [
    "Ighm",
    "Jchain",
    "Igkc",
    "Ugt2b38",
    "Dio1"
]

comparison = pd.DataFrame({
    "full_log2FC": full_results.loc[
        genes, "log2FoldChange"
    ],
    "without_C15_log2FC": new_results.loc[
        genes, "log2FoldChange"
    ],
    "full_padj": full_results.loc[
        genes, "padj"
    ],
    "without_C15_padj": new_results.loc[
        genes, "padj"
    ]
})

print("\nSensitivity comparison:")
print(comparison.to_string(
    float_format=lambda x: f"{x:.3g}"
))

comparison.to_csv(
    "results/c15_sensitivity_comparison.csv"
)

print("\nSensitivity comparison saved!")
