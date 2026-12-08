import pandas as pd
import matplotlib.pyplot as plt

# Load our QC summary
df = pd.read_csv("results/qc_summary.csv")

assert len(df) == 11

# Sort samples by age
df = df.sort_values(["age", "sample"])

# Create short labels
df["label"] = (
    df["sample"].str.split("_").str[0]
    + "\n"
    + df["age"].astype(str)
    + "m"
)

# Create the figure
plt.figure(figsize=(11, 5))

plt.bar(df["label"], df["detected_genes"])

plt.xlabel("Mouse sample (age in months)")
plt.ylabel("Number of genes with nonzero counts")
plt.title("Detected Genes per Sample — Mouse Liver")
plt.ylim(bottom=0)

plt.tight_layout()

# Save the figure
plt.savefig("results/detected_genes_qc.png", dpi=300)
plt.close()

print("Detected-gene QC figure saved!")
