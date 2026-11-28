
import csv
from collections import defaultdict
from itertools import product
from pathlib import Path

# =========================================
# CONFIGURATION
# =========================================

DATA = Path("data")

# Adjust this directory if your STRING CSVs
# are stored somewhere else.
STRING_DIR = DATA / "string_csv"

INTERACTIONS_FILE = (
    STRING_DIR / "highest_conf_interactions.csv"
)

MAPPING_FILE = (
    STRING_DIR / "string_to_uniprot.csv"
)

PROTEIN_FILE = (
    DATA / "uniprot_csv" / "Protein.csv"
)

OUTPUT_DIR = DATA / "string_uniprot_csv"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FILE = (
    OUTPUT_DIR / "uniprot_highest_conf_interactions.csv"
)

UNMAPPED_FILE = OUTPUT_DIR / "unmapped_string_ids.csv"


# =========================================
# MAIN
# =========================================

def main():
    print("Starting STRING to UniProt conversion...",
          flush=True)

    # -------------------------------------
    # 1. Load human UniProt proteins
    # -------------------------------------

    human_proteins = set()

    with PROTEIN_FILE.open(
        newline="", encoding="utf-8"
    ) as f:
        for row in csv.DictReader(f):
            if row["organism_id"].strip() == "9606":
                human_proteins.add(row["protein_id"].strip())

    print(
        f"Human UniProt proteins: "
        f"{len(human_proteins):,}",
        flush=True
    )

    # -------------------------------------
    # 2. Build STRING -> UniProt mapping
    # -------------------------------------

    string_mapping = defaultdict(set)

    with MAPPING_FILE.open(
        newline="", encoding="utf-8"
    ) as f:
        for row in csv.DictReader(f):
            string_id = row["string_id"].strip()
            uniprot_id = row["uniprot_id"].strip()

            # Only keep proteins in our database
            if uniprot_id in human_proteins:
                string_mapping[string_id].add(uniprot_id)

    print(
        f"STRING IDs with human UniProt mappings: "
        f"{len(string_mapping):,}",
        flush=True
    )

    # Convert mapping sets to sorted lists
    for string_id in string_mapping:
        string_mapping[string_id] = sorted(
            string_mapping[string_id]
        )

    # -------------------------------------
    # 3. Expand STRING interactions
    # -------------------------------------

    total_interactions = 0
    mapped_interactions = 0
    expanded_interactions = 0

    unmapped_ids = set()

    with INTERACTIONS_FILE.open(
        newline="", encoding="utf-8"
    ) as input_file, OUTPUT_FILE.open(
        "w", newline="", encoding="utf-8"
    ) as output_file:

        reader = csv.DictReader(input_file)

        writer = csv.writer(output_file)

        writer.writerow([
            "protein1",
            "protein2",
            "combined_score",
            "string_id_1",
            "string_id_2"
        ])

        for row in reader:
            total_interactions += 1

            string_id_1 = row["protein1"].strip()
            string_id_2 = row["protein2"].strip()

            score = row["combined_score"]

            proteins_1 = string_mapping.get(
                string_id_1, []
            )

            proteins_2 = string_mapping.get(
                string_id_2, []
            )

            if not proteins_1:
                unmapped_ids.add(string_id_1)

            if not proteins_2:
                unmapped_ids.add(string_id_2)

            # Both endpoints must have mappings
            if not proteins_1 or not proteins_2:
                continue

            mapped_interactions += 1

            # Cartesian product of all mappings
            for uniprot_1, uniprot_2 in product(
                proteins_1, proteins_2
            ):
                writer.writerow([
                    uniprot_1,
                    uniprot_2,
                    score,
                    string_id_1,
                    string_id_2
                ])

                expanded_interactions += 1

            if total_interactions % 10000 == 0:
                print(
                    f"Processed {total_interactions:,} "
                    f"STRING interactions | "
                    f"Generated {expanded_interactions:,} "
                    f"UniProt pairs",
                    flush=True
                )

    # -------------------------------------
    # 4. Save unmapped STRING identifiers
    # -------------------------------------

    with UNMAPPED_FILE.open(
        "w", newline="", encoding="utf-8"
    ) as f:
        writer = csv.writer(f)
        writer.writerow(["string_id"])

        for string_id in sorted(unmapped_ids):
            writer.writerow([string_id])

    # -------------------------------------
    # 5. Final summary
    # -------------------------------------

    print("\n=== CONVERSION RESULTS ===", flush=True)

    print(
        f"Original interactions: "
        f"{total_interactions:,}"
    )

    print(
        f"Interactions with both endpoints mapped: "
        f"{mapped_interactions:,}"
    )

    print(
        f"Expanded UniProt interaction rows: "
        f"{expanded_interactions:,}"
    )

    print(
        f"Unmapped STRING IDs: "
        f"{len(unmapped_ids):,}"
    )

    print(
        f"\nSaved interactions to: "
        f"{OUTPUT_FILE.resolve()}"
    )

    print(
        f"Saved unmapped IDs to: "
        f"{UNMAPPED_FILE.resolve()}"
    )

    print("Original CSVs were not modified.")


if __name__ == "__main__":
    main()
