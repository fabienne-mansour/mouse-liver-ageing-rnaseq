import csv
import gzip
from collections import Counter

# Sample provisionally excluded after QC
excluded = "F3_384Bulk_Plate1_S123"

# Input files containing our original 12 samples
metadata_file = "data/processed/liver_3m_18m_metadata.csv"
counts_file = "data/processed/liver_3m_18m_counts.csv.gz"

# New QC-filtered files
qc_metadata = "data/processed/liver_3m_18m_qc_metadata.csv"
qc_counts = "data/processed/liver_3m_18m_qc_counts.csv.gz"

# STEP 1: Filter the metadata
with open(metadata_file, newline="") as f:
    reader = csv.DictReader(f)
    columns = reader.fieldnames
    original = list(reader)

assert len(original) == 12
assert sum(s["Sample name"] == excluded for s in original) == 1

selected = [
    s for s in original
    if s["Sample name"] != excluded
]

assert len(selected) == 11

# Save the new metadata
with open(qc_metadata, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=columns)
    writer.writeheader()
    writer.writerows(selected)

# STEP 2: Filter the gene-count matrix
sample_names = [s["Sample name"] for s in selected]

with gzip.open(counts_file, "rt", newline="") as f:
    reader = csv.reader(f)
    header = next(reader)

    assert set(header[1:]) == {
        s["Sample name"] for s in original
    }

    indices = [header.index(name) for name in sample_names]

    with gzip.open(qc_counts, "wt", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["gene"] + sample_names)

        for row in reader:
            writer.writerow([row[0]] + [row[i] for i in indices])

# STEP 3: Summarise the new study population
counts = Counter(
    (s["characteristics: age"], s["characteristics: sex"])
    for s in selected
)

print("Original samples:", len(original))
print("QC-filtered samples:", len(selected))
print("Excluded:", excluded)

for age in ["3", "18"]:
    for sex in ["f", "m"]:
        print(
            f"Age: {age} months | "
            f"Sex: {sex} | "
            f"Samples: {counts[(age, sex)]}"
        )

print("QC-filtered files saved successfully!")
