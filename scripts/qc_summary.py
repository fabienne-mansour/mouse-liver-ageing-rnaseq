import csv
import gzip

metadata_file = "data/processed/liver_3m_18m_qc_metadata.csv"
counts_file = "data/processed/liver_3m_18m_qc_counts.csv.gz"
output_file = "results/qc_summary.csv"

# Read our 11 samples' metadata
with open(metadata_file) as f:
    metadata = list(csv.DictReader(f))

sample_names = [s["Sample name"] for s in metadata]

# Read our quality-controlled gene-count matrix
with gzip.open(counts_file, "rt") as f:
    reader = csv.reader(f)
    header = next(reader)

    # Verify correct sample order
    assert header[1:] == sample_names

    total_counts = [0] * len(sample_names)
    detected_genes = [0] * len(sample_names)

    for row in reader:

        # Skip technical counting categories
        if row[0].startswith("__"):
            continue

        # Count only genuine gene rows
        for i, value in enumerate(row[1:]):
            count = int(value)

            total_counts[i] += count

            if count > 0:
                detected_genes[i] += 1


# Save our sample-level QC results
with open(output_file, "w", newline="") as f:
    writer = csv.writer(f)

    writer.writerow([
        "sample", "age", "sex",
        "total_counts", "detected_genes"
    ])

    for i, sample in enumerate(metadata):
        writer.writerow([
            sample["Sample name"],
            sample["characteristics: age"],
            sample["characteristics: sex"],
            total_counts[i],
            detected_genes[i]
        ])

        print(
            f"Age: {sample['characteristics: age']} | "
            f"Sex: {sample['characteristics: sex']} | "
            f"Counts: {total_counts[i]:,} | "
            f"Detected genes: {detected_genes[i]:,}"
        )

print("\nQC summary saved:", output_file)
