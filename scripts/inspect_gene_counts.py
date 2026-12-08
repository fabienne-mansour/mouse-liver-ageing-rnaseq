import gzip
import csv
from itertools import islice

file = "data/raw/GSE132040_gene_counts.csv.gz"

young = "A6_384Bulk_Plate1_S6"
old = "C11_384Bulk_Plate2_S59"

with gzip.open(file, "rt") as f:
    reader = csv.reader(f)
    header = next(reader)

    # Match sample names to their column positions
    columns = {
        name.removesuffix(".gencode.vM19"): i
        for i, name in enumerate(header)
    }

    print("Gene | Young sample | Old sample")

    for row in islice(reader, 5):
        gene = row[0]
        young_count = row[columns[young]]
        old_count = row[columns[old]]

        print(gene, "|", young_count, "|", old_count)
