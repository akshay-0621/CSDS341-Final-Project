"""Read-only relationship-specific graph degree analysis.
Place in backend/analysis/graph_statistics.py and run from the repo root.
"""
from collections import Counter
from pathlib import Path
import csv
import math
import os
import statistics

import psycopg
from psycopg import sql
from dotenv import load_dotenv

BACKEND = Path(__file__).resolve().parents[1]
OUTPUT = BACKEND / "analysis" / "results" / "graph_statistics"
load_dotenv(BACKEND / ".env")

# relationship, endpoint A table/key, endpoint B table/key, edge columns
RELATIONS = [
    ("Protein_Gene", "Protein", "protein_id", "Gene", "ensembl_gene_id", "protein_id", "ensembl_gene_id"),
    ("Gene_Disease", "Gene", "ensembl_gene_id", "Disease", "disease_id", "ensembl_gene_id", "disease_id"),
    ("Protein_Domain", "Protein", "protein_id", "Domain", "domain_id", "protein_id", "domain_id"),
    ("Protein_GO", "Protein", "protein_id", "GO_Term", "go_id", "protein_id", "go_id"),
    ("Domain_GO", "Domain", "domain_id", "GO_Term", "go_id", "domain_id", "go_id"),
    ("Interaction", "Protein", "protein_id", "Protein", "protein_id", "protein1", "protein2"),
]

def ident(name):
    return sql.Identifier(name)

def degree_query(relation, entity, key, endpoint, other_endpoint=None):
    # For Interaction, combine both endpoint columns before counting.
    endpoint_rows = sql.SQL('SELECT {endpoint} AS id FROM "Data".{relation}').format(
        endpoint=ident(endpoint), relation=ident(relation))
    if other_endpoint is not None:
        endpoint_rows += sql.SQL(' UNION ALL SELECT {other} AS id FROM "Data".{relation}').format(
            other=ident(other_endpoint), relation=ident(relation))
    return sql.SQL('''
        WITH endpoint_rows AS ({endpoint_rows}),
        degrees AS (
            SELECT id, COUNT(*) AS degree
            FROM endpoint_rows GROUP BY id
        )
        SELECT e.{key}::text AS entity_id,
               COALESCE(d.degree, 0)::bigint AS degree
        FROM "Data".{entity} e
        LEFT JOIN degrees d ON e.{key} = d.id
        ORDER BY degree DESC, entity_id
    ''').format(endpoint_rows=endpoint_rows, key=ident(key), entity=ident(entity))


def percentile(sorted_values, p):
    """Linear interpolation, equivalent to percentile_cont for these values."""
    if not sorted_values:
        return None
    pos = (len(sorted_values) - 1) * p
    lo, hi = math.floor(pos), math.ceil(pos)
    return sorted_values[lo] + (pos - lo) * (sorted_values[hi] - sorted_values[lo])

def summarize(relation, entity, degrees, population):
    values = sorted(degrees if population == "all" else [d for d in degrees if d > 0])
    n = len(values)
    return {
        "relationship": relation, "entity_type": entity, "population": population,
        "entities": n, "zero_degree": values.count(0),
        "zero_pct": round(100 * values.count(0) / n, 4) if n else None,
        "degree_sum": sum(values), "min": values[0] if n else None,
        "mean": round(statistics.mean(values), 6) if n else None,
        "median": percentile(values, .5), "p90": percentile(values, .9),
        "p95": percentile(values, .95), "p99": percentile(values, .99),
        "max": values[-1] if n else None,
    }


def write_csv(name, rows, fields=None):
    with (OUTPUT / name).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def plots(distributions, summaries):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("Matplotlib unavailable; CSVs saved. Install matplotlib to generate charts.")
        return
    # Each relationship gets one figure; positive degrees only on logarithmic axes.
    for relation, groups in distributions.items():
        fig, ax = plt.subplots(figsize=(8, 5))
        for entity, counts in groups.items():
            positive = sorted((d, n) for d, n in counts.items() if d > 0)
            total = sum(n for _, n in positive)
            if not total:
                continue
            remaining = total
            xs, ys = [], []
            for degree, count in positive:
                xs.append(degree)
                ys.append(remaining / total)
                remaining -= count
            ax.step(xs, ys, where="pre", marker=".", label=entity)
        ax.set(xscale="log", yscale="log", xlabel="Relationship-specific degree",
               ylabel="Fraction of connected entities with degree ≥ x",
               title=f"{relation}: positive-degree distribution")
        if ax.lines:
            ax.legend()
        ax.grid(True, which="both", alpha=.2)
        fig.tight_layout()
        fig.savefig(OUTPUT / f"{relation}_ccdf.png", dpi=160)
        plt.close(fig)
    rows = [r for r in summaries if r["population"] == "all" and r["entities"]]
    if rows:
        fig, ax = plt.subplots(figsize=(9, 6))
        labels = [f'{r["relationship"]} / {r["entity_type"]}' for r in rows]
        ax.barh(labels, [r["zero_pct"] for r in rows])
        ax.invert_yaxis()
        ax.set(xlim=(0, 100), xlabel="Entities with zero degree (%)", title="Relationship coverage by entity type")
        fig.tight_layout()
        fig.savefig(OUTPUT / "zero_degree_coverage.png", dpi=160)
        plt.close(fig)

def main():
    url = os.getenv("DATABASE_URL")
    if not url:
        raise RuntimeError(f"DATABASE_URL not found in environment or {BACKEND / '.env'}")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    summaries, histograms, hubs, checks = [], [], [], []
    distributions = {}
    with psycopg.connect(url) as conn:
        conn.execute("SET TRANSACTION ISOLATION LEVEL REPEATABLE READ, READ ONLY")
        with conn.cursor() as cur:
            for relation, a, ak, b, bk, ac, bc in RELATIONS:
                cur.execute(sql.SQL('SELECT COUNT(*) FROM "Data".{}').format(ident(relation)))
                edge_count = cur.fetchone()[0]
                endpoints = [(a, ak, ac, bc)] if relation == "Interaction" else [(a, ak, ac, None), (b, bk, bc, None)]
                if relation == "Interaction":
                    cur.execute('SELECT COUNT(*) FROM "Data"."Interaction" WHERE protein1 >= protein2')
                    invalid = cur.fetchone()[0]
                    if invalid:
                        raise ValueError(f"Interaction contains {invalid} noncanonical/self-loop rows; check data before analysis.")
                distributions[relation] = {}
                for entity, key, endpoint, other in endpoints:
                    cur.execute(degree_query(relation, entity, key, endpoint, other))
                    rows = cur.fetchall()
                    degrees = [d for _, d in rows]
                    counts = Counter(degrees)
                    distributions[relation][entity] = counts
                    for population in ("all", "connected"):
                        summaries.append(summarize(relation, entity, degrees, population))
                    histograms.extend({"relationship": relation, "entity_type": entity, "degree": d, "entity_count": n} for d, n in sorted(counts.items()))
                    hubs.extend({"relationship": relation, "entity_type": entity, "rank": i, "entity_id": eid, "degree": d} for i, (eid, d) in enumerate((r for r in rows[:20] if r[1] > 0), 1))
                    expected = edge_count * (2 if relation == "Interaction" else 1)
                    observed = sum(degrees)
                    checks.append({"relationship": relation, "entity_type": entity, "edge_rows": edge_count, "expected_degree_sum": expected, "observed_degree_sum": observed, "passed": observed == expected})
                    print(f"{relation:16} {entity:8} edges={edge_count:8,} nodes={len(rows):8,} connected={len(rows)-counts[0]:8,} max={max(degrees, default=0):8,} check={'OK' if observed == expected else 'FAIL'}")
    write_csv("degree_summary.csv", summaries)
    write_csv("degree_distribution.csv", histograms, ["relationship", "entity_type", "degree", "entity_count"])
    write_csv("top_hubs.csv", hubs, ["relationship", "entity_type", "rank", "entity_id", "degree"])
    write_csv("degree_checks.csv", checks)
    plots(distributions, summaries)
    print(f"\nSaved results to {OUTPUT}")
    if not all(r["passed"] for r in checks):
        raise RuntimeError("Degree consistency check failed; inspect degree_checks.csv before interpreting results.")


if __name__ == "__main__":
    main()
