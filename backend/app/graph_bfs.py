"""Exact unweighted reachability; separate from weighted nearest neighbors."""
from pathlib import Path
import os

ENTITY_TYPES = ('protein', 'gene', 'disease', 'domain', 'go_term')


def find_reachable_entities(start_id: str, start_type: str, max_hops: int = 3,
                            target_type: str | None = None, graph_method: str = 'B') -> list[dict]:
    """Return every distinct matching entity, minimum hops, one shortest path.

    None target means all types. Seed excluded. No limit, weights, or adjustments.
    """
    import psycopg
    from psycopg.rows import dict_row
    from dotenv import load_dotenv
    if not isinstance(start_id, str) or not start_id.strip():
        raise ValueError('Provide a start ID')
    if start_type not in ENTITY_TYPES or (target_type is not None and target_type not in ENTITY_TYPES):
        raise ValueError(f'Entity types must be in {ENTITY_TYPES}')
    if type(max_hops) is not int or max_hops < 0:
        raise ValueError('max_hops must be a nonnegative integer')
    if graph_method not in ('A', 'B'):
        raise ValueError('graph_method must be A or B')
    load_dotenv(Path(__file__).resolve().parents[1] / '.env')
    url = os.environ.get('DATABASE_URL')
    if not url:
        raise RuntimeError('DATABASE_URL missing from backend/.env')
    with psycopg.connect(url, row_factory=dict_row) as conn, conn.cursor() as cur:
        cur.execute('''SELECT * FROM "Data".find_reachable_entities(%s::text,%s::text,%s::integer,%s::text,%s::text)
                       ORDER BY hops, entity_type COLLATE "C", entity_id COLLATE "C"''',
                    (start_id,start_type,max_hops,target_type,graph_method))
        return cur.fetchall()
