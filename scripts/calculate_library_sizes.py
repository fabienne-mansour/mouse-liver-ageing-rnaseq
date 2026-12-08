import csv
import gzip

# Our files
metadata_file = "data/processed/liver_3m_18m_metadata.csv"
counts_file = "data/raw/GSE132040_gene_counts.csv.gz"

output_counts = "data/processed/liver_3m_18m_counts.csv.gz"
output_summary = "results/library_sizes_initial_gene_only.csv"

# Step 1: Read our 12 selected samples
with open(metadata_file, newline="") as f:
    metadata = list(csv.DictReader(f))

samples = [s["Sample name"] for s in metadata]

assert len(samples) == 12
assert len(set(samples)) == 12

# Step 2: Open the original count matrix
with gzip.open(counts_file, "rt", newline="") as f:
    reader = csv.reader(f)
    header = next(reader)

    # Match sample names to count columns
    positions = {
        name.removesuffix(".gencode.vM19"): i
        for i, name in enumerate(header)
    }

    missing = [name for name in samples if name not in positions]
    if missing:
        raise ValueError(f"Missing samples: {missing}")

    indices = [positions[name] for name in samples]
    totals = [0] * len(samples)

            # Create the 12-sample count matrix
    with gzip.open(output_counts, "wt", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["gene"] + samples)

        for row in reader:
            values = [int(row[i]) for i in indices]
            writer.writerow([row[0]] + values)

            # Only add counts from genuine gene rows
            if not row[0].startswith("__"):
                for i, value in enumerate(values):
                    totals[i] += value

# Step 3: Save the library-size summary
with open(output_summary, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["sample", "age", "sex", "total_counts"])
    for sample, total, info in zip(samples, totals, metadata):
        age = info["characteristics: age"]
        sex = info["characteristics: sex"]

        writer.writerow([sample, age, sex, total])

        print(
            f"Age: {age} months | Sex: {sex} | "
            f"Total counts: {total:,}"
        )

print("\nSaved:", output_counts)
print("Saved:", output_summary)
