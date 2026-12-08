import csv
import gzip

file = "data/processed/liver_3m_18m_counts.csv.gz"

with gzip.open(file, "rt") as f:
    reader = csv.reader(f)
    header = next(reader)

    samples = header[1:]

    total_counts = [0] * len(samples)
    detected_genes = [0] * len(samples)

    for row in reader:
        for i, value in enumerate(row[1:]):
            count = int(value)

            total_counts[i] += count

            if count > 0:
                detected_genes[i] += 1

print("Sample | Total counts | Detected genes")

for sample, total, genes in zip(
    samples, total_counts, detected_genes
):
    print(f"{sample} | {total:,} | {genes:,}")
