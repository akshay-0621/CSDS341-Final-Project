
import pandas as pd
from pathlib import Path

DATA = Path("data")
FINAL = DATA / "FINAL"

FINAL.mkdir(parents=True, exist_ok=True)

# 1. Read Ensembl dataset
gene = pd.read_csv(
    DATA / "Gene_ENS.txt",
    sep=None,
    engine="python",
    dtype=str
)

print("Original rows:", len(gene))
print("Original columns:", gene.columns.tolist())

original_count = len(gene)

# 2. Rename columns
gene = gene.rename(columns={
    "Gene stable ID": "ensembl_gene_id",
    "Gene name": "gene_name",
    "Gene description": "description",
    "Gene type": "gene_type",
    "Chromosome/scaffold name": "chromosome"
})

# 3. Retain desired attributes
gene = gene[
    [
        "ensembl_gene_id",
        "gene_name",
        "description",
        "gene_type",
        "chromosome"
    ]
].copy()

# 4. Clean whitespace
for column in gene.columns:
    gene[column] = gene[column].str.strip()

# 5. Validate Ensembl gene IDs
if not gene["ensembl_gene_id"].str.fullmatch(
    r"ENSG\d{11}", na=False
).all():
    raise ValueError("Invalid Ensembl gene IDs found.")

# 6. Validate primary key uniqueness
if gene["ensembl_gene_id"].duplicated().any():
    raise ValueError("Duplicate Ensembl gene IDs found.")

# 7. Validate foreign key coverage
valid_genes = set(gene["ensembl_gene_id"])
for filename in ["Protein_Gene_For_DB.csv", "Gene_Disease.csv"]:

    referenced = pd.read_csv(
        FINAL / filename,
        usecols=["ensembl_gene_id"],
        dtype=str
    )

    missing = (
        set(referenced["ensembl_gene_id"])
        - valid_genes
    )

    if missing:
        raise ValueError(
            f"{filename}: {len(missing)} missing gene IDs"
        )

    print(f"{filename}: 100% gene coverage")

# 8. Preserve all gene rows
assert len(gene) == original_count

gene = gene.sort_values("ensembl_gene_id")

# 9. Export
output = FINAL / "Gene.csv"

gene.to_csv(output, index=False)

# 10. Summary
print("\n--- Gene Summary ---")
print("Total genes:", len(gene))
print("Unique genes:", gene["ensembl_gene_id"].nunique())

print("\nGene types:")
print(gene["gene_type"].value_counts())

print("\nMissing values:")
print(gene.isna().sum())

print(f"\nFile size: {output.stat().st_size / 1e6:.2f} MB")
print("Gene.csv successfully created.")
