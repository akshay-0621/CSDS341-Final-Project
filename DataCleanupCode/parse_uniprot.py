
import csv
import gzip
import re
from pathlib import Path
from contextlib import ExitStack
from Bio import SwissProt

# =========================================
# CONFIGURATION
# =========================================

INPUT_FILE = Path("data/uniprot_sprot.dat")
OUTPUT_DIR = Path("data/uniprot_csv")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Only keep database cross-references useful
# for our Protein Relationship Analyzer.
KEEP_DATABASES = {
    "Ensembl",
    "EnsemblFungi",
    "EnsemblMetazoa",
    "EnsemblPlants",
    "EnsemblProtists",
    "EnsemblBacteria",
    "GeneID",
    "RefSeq",
    "STRING",
    "InterPro",
    "Pfam",
    "GO",
    "Reactome",
    "KEGG",
    "OrthoDB",
    "eggNOG",
    "OpenTargets",
}

# PTM-related feature types
PTM_TYPES = {"MOD_RES", "CARBOHYD", "LIPID"}

# Other sequence features worth keeping
FEATURE_TYPES = {
    "DOMAIN", "REGION", "MOTIF",
    "TRANSMEM", "INTRAMEM",
    "ACT_SITE", "BINDING",
    "DISULFID", "CROSSLNK",
}

# Output file schemas
SCHEMAS = {
    "Protein": [
        "protein_id", "entry_name", "protein_name",
        "reviewed", "protein_existence",
        "organism_id",
    ],
    "Protein_Sequence": [
        "protein_id", "sequence", "length",
        "molecular_weight", "crc64",
    ],
    "Organism": [
        "organism_id", "organism_name",
    ],
    "Protein_Gene": [
        "protein_id", "gene_name",
        "name_type",
    ],
    "Protein_Ensembl": [
        "protein_id", "ensembl_database",
        "transcript_id", "ensembl_protein_id",
        "ensembl_gene_id",
    ],
    "Protein_GO": [
        "protein_id", "go_id", "go_category",
        "go_name", "evidence",
    ],
    "Protein_InterPro": [
        "protein_id", "interpro_id",
        "interpro_name",
    ],
    "Protein_Modification": [
        "protein_id", "feature_type",
        "position_start", "position_end",
        "residue", "description",
        "evidence", "sequence_ref",
    ],
    "Protein_Feature": [
        "protein_id", "feature_type",
        "position_start", "position_end",
        "description", "evidence",
        "sequence_ref",
    ],
    "Protein_External_ID": [
        "protein_id", "database_name",
        "external_id",
    ],
}

# =========================================
# HELPER FUNCTIONS
# =========================================

def first_name(description):
    """Get a readable name from UniProt DE."""
    match = re.search(
        r"(?:RecName|SubName): Full=([^;{]+)",
        description or ""
    )
    if match:
        return match.group(1).strip()
    return description or ""


def items(value):
    """Convert a list, string or missing value to a list."""
    if value is None:
        return []
    if isinstance(value, (list, tuple, set)):
        return list(value)
    return [value]


def qualifier(feature, key):
    """Read a feature qualifier as a string."""
    values = items(feature.qualifiers.get(key, []))
    return "; ".join(str(v) for v in values)


def feature_positions(feature):
    """Convert Biopython's 0-based positions to
    UniProt's 1-based inclusive coordinates."""
    location = feature.location

    if location is None:
        return "", "", ""

    try:
        start = int(location.start) + 1
        end = int(location.end)
    except (ValueError, TypeError):
        start, end = "", ""

    sequence_ref = getattr(location, "ref", None) or ""

    return start, end, sequence_ref


def opening_file(path):
    """Support plain .dat and compressed .dat.gz files."""
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


# =========================================
# MAIN EXTRACTION
# =========================================

def main():
    print("Starting UniProt parser...", flush=True)
    print(f"Working directory: {Path.cwd()}", flush=True)
    print(f"Input file: {INPUT_FILE.resolve()}", flush=True)

    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    print(
        f"Input file size: {INPUT_FILE.stat().st_size / (1024**3):.2f} GB",
        flush=True
    )

    seen_organisms = set()
    record_count = 0

    with ExitStack() as stack:
        writers = {}

        for table_name, columns in SCHEMAS.items():
            path = OUTPUT_DIR / f"{table_name}.csv"

            file = stack.enter_context(
                open(path, "w", newline="", encoding="utf-8")
            )

            writer = csv.writer(file)
            writer.writerow(columns)
            writers[table_name] = writer

        source = stack.enter_context(opening_file(INPUT_FILE))

        print("Input file opened successfully!", flush=True)
        print("Beginning protein parsing...", flush=True)

        for record in SwissProt.parse(source):
            if not record.accessions:
                continue

            protein_id = record.accessions[0]
            organism_id = (
                record.taxonomy_id[0]
                if record.taxonomy_id else ""
            )

            # ---------------------------------
            # 1. ORGANISM
            # ---------------------------------
            if organism_id and organism_id not in seen_organisms:
                writers["Organism"].writerow([
                    organism_id,
                    record.organism,
                ])
                seen_organisms.add(organism_id)

            # ---------------------------------
            # 2. PROTEIN
            # ---------------------------------
            writers["Protein"].writerow([
                protein_id,
                record.entry_name,
                first_name(record.description),
                record.data_class == "Reviewed",
                record.protein_existence,
                organism_id,
            ])

            # ---------------------------------
            # 3. PROTEIN SEQUENCE
            # ---------------------------------
            seqinfo = record.seqinfo or ()
            molecular_weight = (
                seqinfo[1] if len(seqinfo) > 1 else ""
            )
            crc64 = (
                seqinfo[2] if len(seqinfo) > 2 else ""
            )

            writers["Protein_Sequence"].writerow([
                protein_id,
                record.sequence,
                record.sequence_length,
                molecular_weight,
                crc64,
            ])

            # ---------------------------------
            # 4. GENE NAMES
            # ---------------------------------
            seen_gene_names = set()

            for gene in record.gene_name:
                for field, name_type in [
                    ("Name", "primary"),
                    ("Synonyms", "synonym"),
                    ("OrderedLocusNames", "locus"),
                    ("ORFNames", "orf"),
                ]:
                    for name in items(gene.get(field)):
                        name = str(name).strip()

                        key = (name, name_type)

                        if name and key not in seen_gene_names:
                            writers["Protein_Gene"].writerow([
                                protein_id, name, name_type
                            ])
                            seen_gene_names.add(key)

            # ---------------------------------
            # 5. DATABASE CROSS-REFERENCES
            # ---------------------------------
            seen_external = set()

            for xref in record.cross_references:
                if len(xref) < 2:
                    continue

                db = xref[0]
                fields = list(xref[1:])

                if db not in KEEP_DATABASES:
                    continue

                # Store primary external identifier
                external_id = fields[0]

                if external_id and external_id != "-":
                    key = (db, external_id)

                    if key not in seen_external:
                        writers["Protein_External_ID"].writerow([
                            protein_id, db, external_id
                        ])
                        seen_external.add(key)

                # -----------------------------
                # ENSEMBL MAPPINGS
                # -----------------------------
                if db.startswith("Ensembl"):
                    if len(fields) >= 3:
                        writers["Protein_Ensembl"].writerow([
                            protein_id,
                            db,
                            fields[0],
                            fields[1],
                            fields[2],
                        ])

                # -----------------------------
                # GO ANNOTATIONS
                # -----------------------------
                elif db == "GO":
                    if len(fields) >= 3:
                        go_id = fields[0]
                        term = fields[1]

                        category, _, go_name = term.partition(":")

                        writers["Protein_GO"].writerow([
                            protein_id,
                            go_id,
                            category,
                            go_name,
                            fields[2],
                        ])

                # -----------------------------
                # INTERPRO REFERENCES
                # -----------------------------
                elif db == "InterPro":
                    if len(fields) >= 2:
                        writers["Protein_InterPro"].writerow([
                            protein_id,
                            fields[0],
                            fields[1],
                        ])

            # Store secondary UniProt accessions
            for secondary_id in record.accessions[1:]:
                key = ("UniProt_secondary", secondary_id)

                if key not in seen_external:
                    writers["Protein_External_ID"].writerow([
                        protein_id,
                        "UniProt_secondary",
                        secondary_id,
                    ])
                    seen_external.add(key)

            # ---------------------------------
            # 6. SEQUENCE FEATURES AND PTMs
            # ---------------------------------
            for feature in record.features:
                feature_type = feature.type

                if feature_type not in PTM_TYPES | FEATURE_TYPES:
                    continue

                start, end, sequence_ref = feature_positions(
                    feature
                )

                description = qualifier(feature, "note")
                evidence = qualifier(feature, "evidence")

                # PTM annotations
                if feature_type in PTM_TYPES:
                    residue = ""

                    if (
                        isinstance(start, int)
                        and start == end
                        and not sequence_ref
                        and 1 <= start <= len(record.sequence)
                    ):
                        residue = record.sequence[start - 1]

                    writers["Protein_Modification"].writerow([
                        protein_id,
                        feature_type,
                        start,
                        end,
                        residue,
                        description,
                        evidence,
                        sequence_ref,
                    ])

                # Other useful features
                else:
                    writers["Protein_Feature"].writerow([
                        protein_id,
                        feature_type,
                        start,
                        end,
                        description,
                        evidence,
                        sequence_ref,
                    ])

            record_count += 1

            if record_count <= 5 or record_count % 1000 == 0:
                print(
                    f"Processed {record_count:,} proteins...",
                    flush=True
                )

    print("\nFinished!")
    print(f"Total proteins: {record_count:,}")
    print(f"Unique organisms: {len(seen_organisms):,}")
    print(f"CSV files saved to: {OUTPUT_DIR.resolve()}")


if __name__ == "__main__":
    main()
