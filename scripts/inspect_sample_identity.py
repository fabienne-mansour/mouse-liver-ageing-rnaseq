import pandas as pd

metadata = pd.read_csv(
    "data/processed/liver_3m_18m_qc_metadata.csv"
)

for _, row in metadata.iterrows():

    print("\n---------------------------")
    print("Sample:", row["Sample name"])
    print("Title:", row["title"])
    print("Source:", row["source name"])
    print("Description:", row["description"])
    print("BioSample:", row["BioSample"])

print("\nTotal samples:", len(metadata))

print(
    "Unique BioSample accessions:",
    metadata["BioSample"].nunique()
)
