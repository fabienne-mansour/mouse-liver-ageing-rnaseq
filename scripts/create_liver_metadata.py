import gzip
import csv

input_file = "data/raw/GSE132040_MACA_Bulk_metadata.csv.gz"
output_file = "data/processed/liver_3m_18m_metadata.csv"

# Read the original metadata
with gzip.open(input_file, "rt") as f:
    reader = csv.DictReader(f)
    columns = reader.fieldnames

    # Select liver samples aged 3 or 18 months
    selected = [
        row for row in reader
        if row["source name"].startswith("Liver_")
        and row["characteristics: age"] in ["3", "18"]
    ]

# Check the expected number of samples
assert len(selected) == 12, "Unexpected sample count!"

# Save the selected metadata
with open(output_file, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=columns)
    writer.writeheader()
    writer.writerows(selected)

print("Selected samples:", len(selected))
print("Saved to:", output_file)
