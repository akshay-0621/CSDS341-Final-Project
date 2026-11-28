
import csv
import re
from pathlib import Path

# =========================================
# PATHS
# =========================================

DATA = Path("data")

UNIPROT = DATA / "uniprot_csv"
INTERPRO = DATA / "interpro_csv"

GENE_DISEASE = DATA / "Gene_Disease.csv"
DISEASE = DATA / "Disease.csv"

OUTPUT = DATA / "human_filtered"
INTERPRO_OUT = OUTPUT / "interpro_csv"
OPENTARGETS_OUT = OUTPUT / "opentargets_csv"

HUMAN_TAXONOMY_ID = "9606"


# =========================================
# HELPERS
# =========================================

def read_rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)


def normalize_ensembl(identifier):
    """Remove Ensembl version suffix, e.g. ENSG... .12."""
    return re.sub(r"\.\d+$", "", (identifier or "").strip())


def write_filtered(source, destination, keep):
    """Create a NEW filtered CSV; never modify source."""
    destination.parent.mkdir(parents=True, exist_ok=True)

    total = 0
    retained = 0

    with source.open(newline="", encoding="utf-8") as src:
        reader = csv.DictReader(src)

        with destination.open(
            "w", newline="", encoding="utf-8"
        ) as dst:
            writer = csv.DictWriter(
                dst, fieldnames=reader.fieldnames
            )
            writer.writeheader()

            for row in reader:
                total += 1

                if keep(row):
                    writer.writerow(row)
                    retained += 1

                if total % 500000 == 0:
                    print(
                        f"  {source.name}: scanned {total:,}",
                        flush=True
                    )

    print(
        f"{source.name}: {total:,} -> "
        f"{retained:,} rows",
        flush=True
    )

    return total, retained


def add_report(report, name, original, kept):
    report.append({
        "dataset": name,
        "original_count": original,
        "retained_count": kept,
        "retained_percent": (
            round(100 * kept / original, 2)
            if original else 0
        )
    })


# =========================================
# MAIN
# =========================================

def main():
    print("Starting human-focused filtering...", flush=True)

    required = [
        UNIPROT / "Protein.csv",
        UNIPROT / "Protein_Ensembl.csv",
        UNIPROT / "Protein_InterPro.csv",
        INTERPRO / "Domain.csv",
        INTERPRO / "Domain_Relationship.csv",
        GENE_DISEASE,
        DISEASE,
    ]

    for name in [
        "Domain_GO.csv",
        "Domain_Signature.csv",
        "Domain_Publication.csv",
        "Domain_External_Reference.csv",
    ]:
        required.append(INTERPRO / name)

    for path in required:
        if not path.is_file():
            raise FileNotFoundError(
                f"Missing input file: {path}"
            )

    report = []
    OUTPUT.mkdir(parents=True, exist_ok=True)

    # =====================================
    # 1. HUMAN UNIPROT PROTEINS
    # =====================================

    human_proteins = {
        row["protein_id"]
        for row in read_rows(UNIPROT / "Protein.csv")
        if row["organism_id"].strip() == HUMAN_TAXONOMY_ID
    }

    if not human_proteins:
        raise ValueError(
            "No human proteins found in Protein.csv"
        )

    print(
        f"\nHuman UniProt proteins: "
        f"{len(human_proteins):,}",
        flush=True
    )

    # =====================================
    # 2. HUMAN INTERPRO IDS
    # =====================================

    human_domains = {
        row["interpro_id"]
        for row in read_rows(
            UNIPROT / "Protein_InterPro.csv"
        )
        if row["protein_id"] in human_proteins
        and row["interpro_id"]
    }

    print(
        f"Human-associated InterPro IDs: "
        f"{len(human_domains):,}",
        flush=True
    )

    # Load original hierarchy
    relationships = list(
        read_rows(INTERPRO / "Domain_Relationship.csv")
    )

    # Retain parent entries recursively
    retained_domains = set(human_domains)

    changed = True
    while changed:
        changed = False

        for row in relationships:
            parent = row["parent_domain_id"]
            child = row["child_domain_id"]

            if (
                child in retained_domains
                and parent not in retained_domains
            ):
                retained_domains.add(parent)
                changed = True

    print(
        f"Domains including ancestors: "
        f"{len(retained_domains):,}",
        flush=True
    )

    # =====================================
    # 3. FILTER INTERPRO CSVS
    # =====================================

    print("\nFiltering InterPro...", flush=True)

    interpro_files = [
        "Domain.csv",
        "Domain_GO.csv",
        "Domain_Signature.csv",
        "Domain_Publication.csv",
        "Domain_External_Reference.csv",
    ]

    for filename in interpro_files:
        source = INTERPRO / filename
        destination = INTERPRO_OUT / filename

        total, kept = write_filtered(
            source,
            destination,
            lambda row: row["domain_id"]
            in retained_domains
        )

        add_report(report, filename, total, kept)

    total, kept = write_filtered(
        INTERPRO / "Domain_Relationship.csv",
        INTERPRO_OUT / "Domain_Relationship.csv",
        lambda row: (
            row["parent_domain_id"] in retained_domains
            and row["child_domain_id"] in retained_domains
        )
    )

    add_report(
        report, "Domain_Relationship.csv", total, kept
    )

    # =====================================
    # 4. FIND HUMAN ENSEMBL GENES
    # =====================================

    human_genes = set()

    for row in read_rows(
        UNIPROT / "Protein_Ensembl.csv"
    ):
        if row["protein_id"] not in human_proteins:
            continue

        gene_id = normalize_ensembl(
            row["ensembl_gene_id"]
        )

        if re.fullmatch(r"ENSG\d{11}", gene_id):
            human_genes.add(gene_id)

    print(
        f"\nHuman Ensembl genes: "
        f"{len(human_genes):,}",
        flush=True
    )

    # =====================================
    # 5. FILTER GENE-DISEASE
    # =====================================

    print("\nFiltering Open Targets...", flush=True)

    retained_diseases = set()
    matched_genes = set()

    def keep_gene_disease(row):
        gene_id = normalize_ensembl(row["targetId"])

        if gene_id in human_genes:
            matched_genes.add(gene_id)
            retained_diseases.add(row["diseaseId"])
            return True

        return False

    total, kept = write_filtered(
        GENE_DISEASE,
        OPENTARGETS_OUT / "Gene_Disease.csv",
        keep_gene_disease
    )

    add_report(
        report, "Gene_Disease.csv", total, kept
    )

    # =====================================
    # 6. FILTER DISEASE METADATA
    # =====================================

    total, kept = write_filtered(
        DISEASE,
        OPENTARGETS_OUT / "Disease.csv",
        lambda row: row["id"] in retained_diseases
    )

    add_report(report, "Disease.csv", total, kept)

    # =====================================
    # 7. VALIDATE IDENTIFIER COVERAGE
    # =====================================

    catalog_domains = {
        row["domain_id"]
        for row in read_rows(INTERPRO / "Domain.csv")
    }

    available_diseases = {
        row["id"]
        for row in read_rows(DISEASE)
    }

    matched_domains = human_domains & catalog_domains
    matched_diseases = (
        retained_diseases & available_diseases
    )

    print("\n=== IDENTIFIER COVERAGE ===")

    print(
        "InterPro direct ID match: "
        f"{len(matched_domains):,}/"
        f"{len(human_domains):,}"
    )

    print(
        "Ensembl genes with associations: "
        f"{len(matched_genes):,}/"
        f"{len(human_genes):,}"
    )

    print(
        "Disease metadata match: "
        f"{len(matched_diseases):,}/"
        f"{len(retained_diseases):,}"
    )

    # Save unmatched IDs for investigation
    def save_unmatched(filename, column, identifiers):
        path = OUTPUT / filename

        with path.open(
            "w", newline="", encoding="utf-8"
        ) as f:
            writer = csv.writer(f)
            writer.writerow([column])

            for identifier in sorted(identifiers):
                writer.writerow([identifier])

    save_unmatched(
        "unmatched_interpro_ids.csv",
        "interpro_id",
        human_domains - catalog_domains
    )

    save_unmatched(
        "unmatched_ensembl_genes.csv",
        "ensembl_gene_id",
        human_genes - matched_genes
    )

    save_unmatched(
        "unmatched_disease_ids.csv",
        "disease_id",
        retained_diseases - available_diseases
    )

    # =====================================
    # 8. SAVE VALIDATION REPORT
    # =====================================

    with (OUTPUT / "validation_report.csv").open(
        "w", newline="", encoding="utf-8"
    ) as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "dataset",
                "original_count",
                "retained_count",
                "retained_percent",
            ]
        )
        writer.writeheader()
        writer.writerows(report)

    print("\nComplete!", flush=True)
    print(f"New files saved to: {OUTPUT.resolve()}")
    print("All original CSVs remain unchanged.")


if __name__ == "__main__":
    main()
