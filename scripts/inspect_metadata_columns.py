import pandas as pd

metadata = pd.read_csv(
    "data/processed/liver_3m_18m_qc_metadata.csv"
)

print("Number of samples:", len(metadata))
print("\nAvailable metadata columns:\n")

for column in metadata.columns:
    print(column)
