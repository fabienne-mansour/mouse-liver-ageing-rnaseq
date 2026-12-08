import gzip
import csv

sample = "F3_384Bulk_Plate1_S123"

files = [
    "data/raw/GSE132040_gene_counts.csv.gz",
    "data/processed/liver_3m_18m_counts.csv.gz"
]

for file in files:

    with gzip.open(file, "rt") as f:
        reader = csv.reader(f)
        header = next(reader)

        # Find the sample column
        sample_names = [
            name.removesuffix(".gencode.vM19")
            for name in header
        ]

        column = sample_names.index(sample)

        total = 0
        expressed_genes = 0

        for row in reader:
            count = int(row[column])
            total += count

            if count > 0:
                expressed_genes += 1

    print("\nFile:", file)
    print("Total counts:", total)
    print("Genes with nonzero counts:", expressed_genes)
