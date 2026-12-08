import gzip
import csv

# Read sample metadata
with gzip.open(
    "data/raw/GSE132040_MACA_Bulk_metadata.csv.gz", "rt"
) as f:
    metadata = list(csv.DictReader(f))

# Select liver samples aged 3 or 18 months
selected = [
    s for s in metadata
    if s["source name"].startswith("Liver_")
    and s["characteristics: age"] in ["3", "18"]
]

# Read gene-count matrix column names
with gzip.open(
    "data/raw/GSE132040_gene_counts.csv.gz", "rt"
) as f:
    header = next(csv.reader(f))

# Remove annotation suffix for matching
count_samples = {
    name.removesuffix(".gencode.vM19")
    for name in header[1:]
}

# Check matching
matched = 0

for sample in selected:
    name = sample["Sample name"]

    if name in count_samples:
        print(name, "FOUND")
        matched += 1
    else:
        print(name, "MISSING")

print("Matched samples:", matched)
print("Selected samples:", len(selected))
