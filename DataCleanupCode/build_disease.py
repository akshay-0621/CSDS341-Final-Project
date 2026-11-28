
import pandas as pd
from pathlib import Path

# --------------------------------------------------
# 1. File paths
# --------------------------------------------------

DATA = Path("data")
FINAL = DATA / "final"

MIN_ASSOCIATION_SCORE = 0.075

FINAL.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# 2. Read source CSVs
# --------------------------------------------------

disease = pd.read_csv(
    DATA / "opentargets_csv" / "Disease.csv",
    usecols=["id", "name", "description"],
    dtype=str
)

gene_disease = pd.read_csv(
    DATA / "opentargets_csv" / "Gene_Disease.csv",
    dtype=str
)

protein_ensembl = pd.read_csv(
    DATA / "uniprot_csv" / "Protein_Ensembl.csv",
    usecols=["ensembl_gene_id"],
    dtype=str
)

print("Original Disease rows:", len(disease))
print("Original Gene_Disease rows:", len(gene_disease))
print("Original Protein_Ensembl rows:", len(protein_ensembl))

# --------------------------------------------------
# 3. Clean and normalize Ensembl gene IDs
# --------------------------------------------------

def normalize_ensg(series):
    return (
        series.str.strip()
        .str.extract(r"^(ENSG\d{11})(?!\d)", expand=False)
    )

protein_ensembl["ensembl_gene_id"] = normalize_ensg(
    protein_ensembl["ensembl_gene_id"]
)

valid_genes = set(
    protein_ensembl["ensembl_gene_id"].dropna()
)

print(f"\nUnique mapped Ensembl genes: {len(valid_genes):,}")

# --------------------------------------------------
# 4. Prepare Gene_Disease
# --------------------------------------------------

# Verify that aggregationType is always overall
aggregation = gene_disease["aggregationType"].str.strip()

if not aggregation.eq("overall").fillna(False).all():
    raise ValueError("Unexpected aggregationType found.")

# Rename columns to match the final schema
gene_disease = gene_disease.rename(
    columns={
        "targetId": "ensembl_gene_id",
        "diseaseId": "disease_id",
        "associationScore": "association_score",
        "evidenceCount": "evidence_count"
    }
)

# Select final columns
gene_disease = gene_disease[
    [
        "ensembl_gene_id",
        "disease_id",
        "association_score",
        "evidence_count"
    ]
].copy()

# Normalize IDs
gene_disease["ensembl_gene_id"] = normalize_ensg(
    gene_disease["ensembl_gene_id"]
)

gene_disease["disease_id"] = (
    gene_disease["disease_id"].str.strip()
)

# Filter to genes represented in our protein dataset
before_filter = len(gene_disease)

gene_disease = gene_disease[
    gene_disease["ensembl_gene_id"].isin(valid_genes)
].copy()

print(
    "\nAssociations removed by gene filtering:",
    before_filter - len(gene_disease)
)

print(
    "Remaining gene-disease associations:",
    len(gene_disease)
)

# --------------------------------------------------
# 5. Validate association scores
# --------------------------------------------------

gene_disease["association_score"] = pd.to_numeric(
    gene_disease["association_score"],
    errors="raise"
)

invalid_scores = ~gene_disease[
    "association_score"
].between(0, 1)

if invalid_scores.any():
    print(gene_disease[invalid_scores].head(20))
    raise ValueError("Invalid association scores found.")

# Filter associations by minimum score
before_score_filter = len(gene_disease)

gene_disease = gene_disease[
    gene_disease["association_score"] >= MIN_ASSOCIATION_SCORE
].copy()

print(
    f"\nMinimum association score: "
    f"{MIN_ASSOCIATION_SCORE}"
)

print(
    "Associations removed by score filtering:",
    before_score_filter - len(gene_disease)
)

print(
    "Associations remaining:",
    len(gene_disease)
)

# --------------------------------------------------
# 6. Convert evidence counts to integers
# --------------------------------------------------

counts = pd.to_numeric(
    gene_disease["evidence_count"],
    errors="raise"
)

# Check for negative or fractional values
invalid_counts = counts.notna() & (
    (counts < 0) | (counts % 1 != 0)
)

if invalid_counts.any():
    print(gene_disease[invalid_counts].head(20))
    raise ValueError("Invalid evidence counts found.")

# Convert 1.0 -> 1, 2.0 -> 2, etc.
# Int64 allows missing values to remain NULL
gene_disease["evidence_count"] = counts.astype("Int64")

# --------------------------------------------------
# 7. Deduplicate Gene_Disease
# --------------------------------------------------

before_dedup = len(gene_disease)

# Remove completely identical rows
gene_disease = gene_disease.drop_duplicates()

print(
    "Identical associations removed:",
    before_dedup - len(gene_disease)
)

# Check for conflicting composite primary keys
gene_disease_conflicts = gene_disease[
    gene_disease.duplicated(
        subset=["ensembl_gene_id", "disease_id"],
        keep=False
    )
]

if not gene_disease_conflicts.empty:

    gene_disease_conflicts.to_csv(
        DATA / "gene_disease_conflicts.csv",
        index=False
    )

    print(gene_disease_conflicts.head(20))

    raise ValueError(
        "Conflicting gene-disease associations found."
    )

# --------------------------------------------------
# 8. Prepare Disease
# --------------------------------------------------

disease = disease.rename(
    columns={
        "id": "disease_id",
        "name": "disease_name"
    }
)

disease = disease[
    [
        "disease_id",
        "disease_name",
        "description"
    ]
].copy()

for column in disease.columns:
    disease[column] = disease[column].str.strip()

# Get diseases referenced by retained associations
required_diseases = set(
    gene_disease["disease_id"]
)

before_disease_filter = len(disease)

disease = disease[
    disease["disease_id"].isin(required_diseases)
].copy()

print(
    "\nUnreferenced disease rows removed:",
    before_disease_filter - len(disease)
)

# Remove identical disease records
disease = disease.drop_duplicates()

# Check for conflicting disease metadata
disease_conflicts = disease[
    disease.duplicated(
        subset=["disease_id"],
        keep=False
    )
]

if not disease_conflicts.empty:

    disease_conflicts.to_csv(
        DATA / "disease_metadata_conflicts.csv",
        index=False
    )

    print(disease_conflicts.head(20))

    raise ValueError(
        "Conflicting disease metadata found."
    )

# --------------------------------------------------
# 9. Validate primary keys
# --------------------------------------------------

def validate_pk(df, columns, name):

    if df[columns].isna().any().any():
        raise ValueError(f"{name}: NULL primary key")

    if df[columns].eq("").any().any():
        raise ValueError(f"{name}: Empty primary key")

    if df.duplicated(subset=columns).any():
        raise ValueError(f"{name}: Duplicate primary key")

validate_pk(
    disease,
    ["disease_id"],
    "Disease"
)

validate_pk(
    gene_disease,
    ["ensembl_gene_id", "disease_id"],
    "Gene_Disease"
)

# --------------------------------------------------
# 10. Validate foreign keys and gene mappings
# --------------------------------------------------

valid_disease_ids = set(disease["disease_id"])

missing_diseases = (
    set(gene_disease["disease_id"])
    - valid_disease_ids
)

if missing_diseases:

    print("Missing disease IDs:", len(missing_diseases))
    print(sorted(missing_diseases)[:20])

    raise ValueError(
        "Gene_Disease contains missing Disease references."
    )

if not gene_disease["ensembl_gene_id"].isin(valid_genes).all():
    raise ValueError("Unmapped Ensembl gene IDs found.")

# --------------------------------------------------
# 11. Sort final tables
# --------------------------------------------------

disease = (
    disease
    .sort_values("disease_id")
    .reset_index(drop=True)
)

gene_disease = (
    gene_disease
    .sort_values(["ensembl_gene_id", "disease_id"])
    .reset_index(drop=True)
)

# --------------------------------------------------
# 12. Export final CSVs
# --------------------------------------------------

disease.to_csv(
    FINAL / "Disease.csv",
    index=False
)

gene_disease.to_csv(
    FINAL / "Gene_Disease.csv",
    index=False
)

# --------------------------------------------------
# 13. Print summary
# --------------------------------------------------

print("\n--- Final CSV Summary ---")

print(f"Disease:      {len(disease):,} rows")
print(f"Gene_Disease: {len(gene_disease):,} rows")

print("\n--- Gene Coverage ---")

associated_genes = gene_disease[
    "ensembl_gene_id"
].nunique()

print(f"Total mapped genes: {len(valid_genes):,}")
print(f"Genes with associations: {associated_genes:,}")

print(
    "Genes without associations:",
    len(valid_genes) - associated_genes
)

if valid_genes:
    print(
        f"Gene coverage: "
        f"{associated_genes / len(valid_genes):.2%}"
    )

print("\n--- Association Score Statistics ---")
print(gene_disease["association_score"].describe())

print("\n--- Evidence Count Statistics ---")
print(gene_disease["evidence_count"].describe())

print("\n--- Missing Values ---")
print("\nDisease:")
print(disease.isna().sum())

print("\nGene_Disease:")
print(gene_disease.isna().sum())

print("\nBoth CSVs successfully created.")
