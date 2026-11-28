
import csv
import gzip
import xml.etree.ElementTree as ET
from pathlib import Path
from contextlib import ExitStack

# ==========================================
# CONFIGURATION
# ==========================================

INPUT_FILE = Path("data/interpro.xml")
OUTPUT_DIR = Path("data/interpro_csv")

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SCHEMAS = {
    "Domain": [
        "domain_id",
        "domain_name",
        "short_name",
        "domain_type",
        "description",
        "protein_count",
    ],
    "Domain_GO": [
        "domain_id",
        "go_id",
        "go_category",
        "go_name",
    ],
    "Domain_Signature": [
        "domain_id",
        "source_database",
        "signature_id",
        "signature_name",
        "protein_count",
    ],
    "Domain_Relationship": [
        "parent_domain_id",
        "child_domain_id",
    ],
    "Domain_Publication": [
        "domain_id",
        "pubmed_id",
        "title",
        "authors",
        "journal",
        "year",
    ],
    "Domain_External_Reference": [
        "domain_id",
        "database_name",
        "external_id",
    ],
}


# ==========================================
# HELPER FUNCTIONS
# ==========================================

def open_xml(path):
    """Open regular or gzip-compressed XML."""
    if path.suffix == ".gz":
        return gzip.open(path, "rb")
    return open(path, "rb")


def clean_text(element):
    """Extract text from nested XML elements."""
    if element is None:
        return ""

    return " ".join(
        "".join(element.itertext()).split()
    )


def get_text(element, path):
    """Get text from an XML child."""
    return clean_text(element.find(path))


# ==========================================
# MAIN PARSER
# ==========================================

def main():

    print("Starting InterPro parser...", flush=True)
    print(f"Input: {INPUT_FILE.resolve()}", flush=True)

    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    record_count = 0
    seen_relationships = set()

    counts = {
        name: 0 for name in SCHEMAS
    }

    with ExitStack() as stack:

        writers = {}

        # Create CSV files
        for name, columns in SCHEMAS.items():

            path = OUTPUT_DIR / f"{name}.csv"

            file = stack.enter_context(
                open(
                    path,
                    "w",
                    newline="",
                    encoding="utf-8"
                )
            )

            writer = csv.writer(file)
            writer.writerow(columns)
            writers[name] = writer

        source = stack.enter_context(
            open_xml(INPUT_FILE)
        )

        # Stream XML elements
        context = ET.iterparse(
            source,
            events=("start", "end")
        )

        _, root = next(context)

        print("XML opened. Parsing entries...", flush=True)

        for event, elem in context:

            if event != "end" or elem.tag != "interpro":
                continue

            domain_id = elem.get("id")

            # ------------------------------
            # 1. DOMAIN
            # ------------------------------
            writers["Domain"].writerow([
                domain_id,
                get_text(elem, "name"),
                elem.get("short_name", ""),
                elem.get("type", ""),
                clean_text(elem.find("abstract")),
                elem.get("protein_count", ""),
            ])

            counts["Domain"] += 1

            # ------------------------------
            # 2. DOMAIN -> GO
            # ------------------------------
            for item in elem.findall(
                "./class_list/classification"
            ):

                if item.get("class_type") != "GO":
                    continue

                writers["Domain_GO"].writerow([
                    domain_id,
                    item.get("id", ""),
                    get_text(item, "category"),
                    get_text(item, "description"),
                ])

                counts["Domain_GO"] += 1

            # ------------------------------
            # 3. MEMBER SIGNATURES
            # ------------------------------
            for item in elem.findall(
                "./member_list/db_xref"
            ):

                writers["Domain_Signature"].writerow([
                    domain_id,
                    item.get("db", ""),
                    item.get("dbkey", ""),
                    item.get("name", ""),
                    item.get("protein_count", ""),
                ])

                counts["Domain_Signature"] += 1

            # ------------------------------
            # 4. DOMAIN HIERARCHY
            # ------------------------------

            # Parent entries
            for item in elem.findall(
                "./parent_list/rel_ref"
            ):

                parent_id = item.get("ipr_ref")

                relationship = (
                    parent_id,
                    domain_id
                )

                if (
                    parent_id
                    and relationship not in seen_relationships
                ):
                    writers[
                        "Domain_Relationship"
                    ].writerow(relationship)

                    seen_relationships.add(
                        relationship
                    )

                    counts["Domain_Relationship"] += 1

            # Child entries
            for item in elem.findall(
                "./child_list/rel_ref"
            ):

                child_id = item.get("ipr_ref")

                relationship = (
                    domain_id,
                    child_id
                )

                if (
                    child_id
                    and relationship not in seen_relationships
                ):
                    writers[
                        "Domain_Relationship"
                    ].writerow(relationship)

                    seen_relationships.add(
                        relationship
                    )

                    counts["Domain_Relationship"] += 1

            # ------------------------------
            # 5. PUBLICATIONS
            # ------------------------------
            for publication in elem.findall(
                "./pub_list/publication"
            ):

                pubmed_id = ""

                for ref in publication.findall(
                    "./db_xref"
                ):
                    if ref.get("db") == "PUBMED":
                        pubmed_id = ref.get("dbkey", "")
                        break

                writers["Domain_Publication"].writerow([
                    domain_id,
                    pubmed_id,
                    get_text(publication, "title"),
                    get_text(publication, "author_list"),
                    get_text(publication, "journal"),
                    get_text(publication, "year"),
                ])

                counts["Domain_Publication"] += 1

            # ------------------------------
            # 6. EXTERNAL REFERENCES
            # ------------------------------
            for item in elem.findall(
                "./external_doc_list/db_xref"
            ):

                writers[
                    "Domain_External_Reference"
                ].writerow([
                    domain_id,
                    item.get("db", ""),
                    item.get("dbkey", ""),
                ])

                counts[
                    "Domain_External_Reference"
                ] += 1

            # ------------------------------
            # PROGRESS & MEMORY CLEANUP
            # ------------------------------
            record_count += 1

            if record_count <= 5 or record_count % 1000 == 0:
                print(
                    f"Processed {record_count:,} "
                    f"InterPro entries...",
                    flush=True
                )

            elem.clear()
            root.clear()

    # ======================================
    # FINAL SUMMARY
    # ======================================

    print("\nParsing complete!", flush=True)

    for name, count in counts.items():
        print(
            f"{name}.csv: {count:,} rows",
            flush=True
        )

    print(
        f"\nSaved to: {OUTPUT_DIR.resolve()}",
        flush=True
    )


if __name__ == "__main__":
    main()
