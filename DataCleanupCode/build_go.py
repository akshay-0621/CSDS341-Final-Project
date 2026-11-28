
import pandas as pd
from pathlib import Path

# --------------------------------------------------
# 1. File paths
# --------------------------------------------------

DATA = Path("data")
FINAL = DATA / "FINAL"

FINAL.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# 2. Read source CSVs
# --------------------------------------------------

protein_go = pd.read_csv(
    DATA / "uniprot_csv" / "Protein_GO.csv",
    dtype=str
)

domain_go = pd.read_csv(
    DATA / "interpro_csv" / "Domain_GO.csv",
    dtype=str
)

print("Original Protein_GO rows:", len(protein_go))
print("Original Domain_GO rows:", len(domain_go))

# --------------------------------------------------
# 3. Clean and standardize values
# --------------------------------------------------

for df in [protein_go, domain_go]:
    for column in df.columns:
        df[column] = df[column].str.strip()

category_map = {
    "C": "cellular_component",
    "F": "molecular_function",
    "P": "biological_process"
}

protein_go["go_category"] = (
    protein_go["go_category"].replace(category_map)
)

# Validate GO IDs and categories
valid_categories = {
    "cellular_component",
    "molecular_function",
    "biological_process"
}

for name, df in [
    ("Protein_GO", protein_go),
    ("Domain_GO", domain_go)
]:
    invalid = df[
        ~df["go_id"].str.fullmatch(r"GO:\d{7}", na=False)
        | ~df["go_category"].isin(valid_categories)
        | df["go_name"].isna()
        | df["go_name"].eq("")
    ]

    if not invalid.empty:
        print(f"\nInvalid rows in {name}:")
        print(invalid.head(20))
        raise ValueError(f"Invalid GO metadata in {name}")


# --------------------------------------------------
# 4. Build GO_Term
# --------------------------------------------------

go_columns = [
    "go_id",
    "go_name",
    "go_category"
]

# Record metadata source
uniprot_terms = protein_go[go_columns].copy()
uniprot_terms["source"] = "UniProt"

interpro_terms = domain_go[go_columns].copy()
interpro_terms["source"] = "InterPro"

# Combine both sources
go_term = pd.concat(
    [uniprot_terms, interpro_terms],
    ignore_index=True
).drop_duplicates()

# Check for conflicting GO categories
category_counts = (
    go_term.groupby("go_id")["go_category"]
    .nunique()
)

category_conflicts = category_counts[
    category_counts > 1
].index

if len(category_conflicts) > 0:
    conflicts = go_term[
        go_term["go_id"].isin(category_conflicts)
    ].sort_values("go_id")

    conflicts.to_csv(
        DATA / "go_category_conflicts.csv",
        index=False
    )

    raise ValueError(
        "Conflicting GO categories found."
    )

# Identify differing names for the same GO ID
name_counts = (
    go_term.groupby("go_id")["go_name"]
    .nunique()
)

name_conflicts = name_counts[
    name_counts > 1
].index

if len(name_conflicts) > 0:
    conflicts = go_term[
        go_term["go_id"].isin(name_conflicts)
    ].sort_values(["go_id", "source"])

    conflicts.to_csv(
        DATA / "go_metadata_conflicts.csv",
        index=False
    )

    print(
        f"\nGO IDs with differing names: "
        f"{len(name_conflicts)}"
    )

    print(conflicts.to_string(index=False))
    print("\nResolving names using UniProt priority.")

# Prefer UniProt metadata over InterPro
source_priority = {
    "UniProt": 0,
    "InterPro": 1
}

go_term["priority"] = (
    go_term["source"].map(source_priority)
)

# Select one metadata row per GO ID
go_term = (
    go_term
    .sort_values(["go_id", "priority", "go_name"])
    .drop_duplicates(subset=["go_id"], keep="first")
    [go_columns]
    .reset_index(drop=True)
)

print(f"\nUnique GO terms: {len(go_term):,}")

# --------------------------------------------------
# 5. Build Protein_GO
# --------------------------------------------------

final_protein_go = (
    protein_go[["protein_id", "go_id"]]
    .drop_duplicates()
    .sort_values(["protein_id", "go_id"])
    .reset_index(drop=True)
)

# --------------------------------------------------
# 6. Build Domain_GO
# --------------------------------------------------

final_domain_go = (
    domain_go[["domain_id", "go_id"]]
    .drop_duplicates()
    .sort_values(["domain_id", "go_id"])
    .reset_index(drop=True)
)

# --------------------------------------------------
# 7. Validate primary keys
# --------------------------------------------------

def validate_pk(df, columns, name):
    if df[columns].isna().any().any():
        raise ValueError(f"{name}: NULL primary key")

    if df[columns].eq("").any().any():
        raise ValueError(f"{name}: Empty primary key")

    if df.duplicated(subset=columns).any():
        raise ValueError(f"{name}: Duplicate primary key")

validate_pk(
    go_term,
    ["go_id"],
    "GO_Term"
)

validate_pk(
    final_protein_go,
    ["protein_id", "go_id"],
    "Protein_GO"
)

validate_pk(
    final_domain_go,
    ["domain_id", "go_id"],
    "Domain_GO"
)

# --------------------------------------------------
# 8. Validate GO foreign keys
# --------------------------------------------------

valid_go_ids = set(go_term["go_id"])

assert final_protein_go["go_id"].isin(
    valid_go_ids
).all()

assert final_domain_go["go_id"].isin(
    valid_go_ids
).all()

# --------------------------------------------------
# 9. Export final CSVs
# --------------------------------------------------

go_term.to_csv(
    FINAL / "GO_Term.csv",
    index=False
)

final_protein_go.to_csv(
    FINAL / "Protein_GO.csv",
    index=False
)

final_domain_go.to_csv(
    FINAL / "Domain_GO.csv",
    index=False
)

# --------------------------------------------------
# 10. Print summary
# --------------------------------------------------

print("\n--- Final CSV Summary ---")

print(f"GO_Term:    {len(go_term):,} rows")
print(f"Protein_GO: {len(final_protein_go):,} rows")
print(f"Domain_GO:  {len(final_domain_go):,} rows")

print("\nDuplicate relationships removed:")

print(
    "Protein_GO:",
    len(protein_go) - len(final_protein_go)
)

print(
    "Domain_GO:",
    len(domain_go) - len(final_domain_go)
)

protein_go_ids = set(final_protein_go["go_id"])
domain_go_ids = set(final_domain_go["go_id"])

print("\nGO term distribution:")

print(
    "Protein-only terms:",
    len(protein_go_ids - domain_go_ids)
)

print(
    "Domain-only terms:",
    len(domain_go_ids - protein_go_ids)
)

print(
    "Shared terms:",
    len(protein_go_ids & domain_go_ids)
)

print("\nGO categories:")
print(go_term["go_category"].value_counts())

print("\nAll three CSVs successfully created.")
