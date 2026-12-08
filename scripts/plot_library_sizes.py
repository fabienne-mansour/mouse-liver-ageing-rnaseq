import pandas as pd
import matplotlib.pyplot as plt

# Load our QC results
df = pd.read_csv("results/qc_summary.csv")

# Check our expected study population
assert len(df) == 11

# Sort samples by age
df = df.sort_values(["age", "sample"])

# Convert total counts into millions
df["counts_millions"] = df["total_counts"] / 1_000_000

# Create short sample labels with ages
df["label"] = (
    df["sample"].str.split("_").str[0]
    + "\n"
    + df["age"].astype(str)
    + "m"
)

# Create the figure
plt.figure(figsize=(11, 5))

plt.bar(df["label"], df["counts_millions"])

plt.xlabel("Mouse sample (age in months)")
plt.ylabel("Gene-assigned counts (millions)")
plt.title("RNA-seq Library Sizes — Mouse Liver")
plt.ylim(bottom=0)

plt.tight_layout()

# Save the scientific figure
plt.savefig("results/library_sizes_qc.png", dpi=300)

plt.close()

print("Figure saved successfully!")
