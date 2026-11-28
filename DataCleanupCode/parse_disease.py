
import pandas as pd
import json

# -------------------------------
# CONFIGURATION
# -------------------------------
INPUT_FILE = "data/diseases.parquet"
OUTPUT_FILE = "Disease.csv"

COLUMNS = [
    "id",
    "name",
    "description",
    "therapeuticAreas",
    "exactSynonyms"
]

# -------------------------------
# READ PARQUET
# -------------------------------
df = pd.read_parquet(
    INPUT_FILE,
    columns=COLUMNS
)

print(f"Loaded {len(df):,} disease records.")

# -------------------------------
# CONVERT LISTS TO JSON STRINGS
# CSV cannot directly store arrays.
# -------------------------------
for col in ["therapeuticAreas", "exactSynonyms"]:
    df[col] = df[col].apply(
        lambda value: json.dumps(
            list(value),
            ensure_ascii=False
        ) if value is not None else "[]"
    )

# -------------------------------
# REMOVE DUPLICATE DISEASE IDs
# -------------------------------
df = df.drop_duplicates(subset=["id"])

# -------------------------------
# EXPORT CSV
# -------------------------------
df.to_csv(
    OUTPUT_FILE,
    index=False,
    encoding="utf-8"
)

print(f"Saved {len(df):,} records to {OUTPUT_FILE}")
print("Columns:", df.columns.tolist())
