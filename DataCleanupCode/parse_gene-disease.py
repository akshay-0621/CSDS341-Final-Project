
import pandas as pd
from pathlib import Path

# -------------------------------
# CONFIGURATION
# -------------------------------
INPUT_FOLDER = Path("data/opentargets")
OUTPUT_FILE = "Gene_Disease.csv"

COLUMNS = [
    "diseaseId",
    "targetId",
    "associationScore",
    "evidenceCount",
    "aggregationType"
]

# -------------------------------
# FIND PARQUET FILES
# -------------------------------
parquet_files = sorted(
    INPUT_FOLDER.glob("*.parquet")
)

if len(parquet_files) != 14:
    raise ValueError(
        f"Expected 14 Parquet files, "
        f"but found {len(parquet_files)}."
    )

print(f"Found {len(parquet_files)} Parquet files.")

# -------------------------------
# READ AND COMBINE
# -------------------------------
all_data = []

for file in parquet_files:
    print(f"Reading {file.name}...")

    df = pd.read_parquet(
        file,
        columns=COLUMNS
    )

    # Keep only overall associations
    df = df[
        df["aggregationType"] == "overall"
    ]

    all_data.append(df)

combined = pd.concat(
    all_data,
    ignore_index=True
)

print(f"Combined rows: {len(combined):,}")

# -------------------------------
# REMOVE DUPLICATES
# -------------------------------
combined = combined.drop_duplicates(
    subset=["diseaseId", "targetId", "aggregationType"]
)

# -------------------------------
# EXPORT CSV
# -------------------------------
combined.to_csv(
    OUTPUT_FILE,
    index=False,
    encoding="utf-8"
)

print(f"Saved {len(combined):,} records to {OUTPUT_FILE}")
print("Columns:", combined.columns.tolist())
