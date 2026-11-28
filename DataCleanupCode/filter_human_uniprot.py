
import csv
import os
import shutil
import tempfile
from pathlib import Path

# =========================================
# CONFIGURATION
# =========================================

DATA_DIR = Path("data/uniprot_csv")
HUMAN_TAXONOMY_ID = "9606"

# =========================================
# MAIN
# =========================================

def main():
    print("Starting human-only UniProt filtering...", flush=True)

    protein_file = DATA_DIR / "Protein.csv"

    if not protein_file.exists():
        raise FileNotFoundError(protein_file)

    # -------------------------------------
    # 1. FIND HUMAN PROTEIN IDS
    # -------------------------------------

    human_ids = set()
    original_count = 0

    with open(protein_file, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)

        for row in reader:
            original_count += 1

            if row["organism_id"].strip() == HUMAN_TAXONOMY_ID:
                human_ids.add(row["protein_id"])

    print(f"Original proteins: {original_count:,}", flush=True)
    print(f"Human proteins: {len(human_ids):,}", flush=True)

    if not human_ids:
        raise ValueError(
            "No human proteins found. "
            "Original files have not been modified."
        )

    # -------------------------------------
    # 2. FILTER EACH CSV
    # -------------------------------------

    for csv_path in sorted(DATA_DIR.glob("*.csv")):

        print(f"\nFiltering {csv_path.name}...", flush=True)

        temp_path = None

        try:
            # Write to a temporary file first,
            # then replace the original when done.
            with tempfile.NamedTemporaryFile(
                mode="w",
                suffix=".csv",
                prefix="human_filter_",
                dir=DATA_DIR,
                newline="",
                encoding="utf-8",
                delete=False
            ) as temp_file:

                temp_path = Path(temp_file.name)

                with open(
                    csv_path,
                    newline="",
                    encoding="utf-8"
                ) as input_file:

                    reader = csv.DictReader(input_file)

                    if not reader.fieldnames:
                        raise ValueError(
                            f"Missing header: {csv_path}"
                        )

                    writer = csv.DictWriter(
                        temp_file,
                        fieldnames=reader.fieldnames
                    )
                    writer.writeheader()

                    original_rows = 0
                    kept_rows = 0

                    for row in reader:
                        original_rows += 1

                        if csv_path.name == "Organism.csv":
                            keep = (
                                row["organism_id"].strip()
                                == HUMAN_TAXONOMY_ID
                            )

                        elif "protein_id" in reader.fieldnames:
                            keep = (
                                row["protein_id"] in human_ids
                            )

                        else:
                            raise ValueError(
                                f"Unknown CSV structure: {csv_path.name}"
                            )

                        if keep:
                            writer.writerow(row)
                            kept_rows += 1

                        if original_rows % 500000 == 0:
                            print(
                                f"  Scanned {original_rows:,} rows...",
                                flush=True
                            )

            # Replace the original CSV only after
            # successfully writing the filtered CSV.
            os.replace(temp_path, csv_path)
            temp_path = None

            print(
                f"  Original rows: {original_rows:,}",
                flush=True
            )
            print(
                f"  Human-only rows: {kept_rows:,}",
                flush=True
            )
            print(
                f"  Removed: {original_rows - kept_rows:,}",
                flush=True
            )

        finally:
            # Clean up temporary file on failure
            if temp_path is not None:
                temp_path.unlink(missing_ok=True)

    print("\nAll UniProt CSVs are now human-only!", flush=True)


if __name__ == "__main__":
    main()
