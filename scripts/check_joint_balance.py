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

for sample in selected:
    age = sample["characteristics: age"]
    sex = sample["characteristics: sex"]
    plate = sample["Sample name"].split("_Plate")[1].split("_")[0]

    counts[(age, sex, plate)] += 1

print("Age | Sex | Plate | Samples")

for age in ["3", "18"]:
    for sex in ["f", "m"]:
        for plate in ["1", "2", "3"]:
            print(
                age, "|", sex, "|",
                plate, "|", counts[(age, sex, plate)]
            )
