import gzip
import csv
from collections import Counter

file = "data/raw/GSE132040_MACA_Bulk_metadata.csv.gz"

with gzip.open(file, "rt") as f:
    samples = list(csv.DictReader(f))

# Select liver samples
liver = [
    s for s in samples
    if s["source name"].startswith("Liver_")
]

# Count samples by age and sex
counts = Counter(
    (s["characteristics: age"],
     s["characteristics: sex"])
    for s in liver
)

# Display the results
for (age, sex), number in sorted(
    counts.items(),
    key=lambda item: (float(item[0][0]), item[0][1])
):
    print(
        f"Age: {age} months | "
        f"Sex: {sex} | Samples: {number}"
    )

print("Total liver samples:", len(liver))
