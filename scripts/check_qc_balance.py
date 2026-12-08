import csv
from collections import Counter

file = "data/processed/liver_3m_18m_qc_metadata.csv"

# Read our 11 remaining samples
with open(file, newline="") as f:
    samples = list(csv.DictReader(f))

counts = Counter()

for sample in samples:
    age = sample["characteristics: age"]
    sex = sample["characteristics: sex"]

    # Extract plate number from sample name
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

print("Total samples:", len(samples))
