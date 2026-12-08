import gzip
import csv
from collections import Counter

file = "data/raw/GSE132040_MACA_Bulk_metadata.csv.gz"

with gzip.open(file, "rt") as f:
    samples = list(csv.DictReader(f))

selected = [
    s for s in samples
    if s["source name"].startswith("Liver_")
    and s["characteristics: age"] in ["3", "18"]
]

counts = Counter()

for s in selected:
    age = s["characteristics: age"]
    plate = s["Sample name"].split("_Plate")[1].split("_")[0]
    counts[(age, plate)] += 1

for age in ["3", "18"]:
    for plate in ["1", "2", "3"]:
        print(
            f"Age: {age} months | Plate: {plate} | "
            f"Samples: {counts[(age, plate)]}"
        )
