"""Python adapter for the eight-argument PostgreSQL graph search."""
import os
from pathlib import Path
import psycopg
from psycopg.rows import dict_row
from dotenv import load_dotenv

WEIGHT_MODES = ('original', 'inverse-degree', 'normalized')
ADJUSTMENT_MODES = ('none', 'schema', 'neighborhood')
ENTITY_TYPES = ('protein', 'gene', 'disease', 'domain', 'go_term')


def find_nearest_neighbors(start_id: str, start_type: str, n: int, target_type: str,
                           max_hops: int = 8, graph_method: str = 'B',
                           weight_mode: str = 'original',
                           adjustment_mode: str = 'none') -> list[dict]:
    """Return rank, entity_id, entity_type, score, hops, path. Score is relevance, not probability."""
    if adjustment_mode not in ADJUSTMENT_MODES:
        raise ValueError(f'adjustment_mode must be one of {ADJUSTMENT_MODES}')
    if weight_mode not in WEIGHT_MODES:
        raise ValueError(f'weight_mode must be one of {WEIGHT_MODES}')
    if graph_method not in ('A', 'B'):
        raise ValueError('graph_method must be A or B')
    if start_type not in ENTITY_TYPES or target_type not in ENTITY_TYPES:
        raise ValueError(f'Entity type must be one of {ENTITY_TYPES}')
    if not isinstance(start_id, str) or not start_id.strip() or n < 1 or max_hops < 1:
        raise ValueError('Provide a start ID and positive n/max_hops')
    load_dotenv(Path(__file__).resolve().parents[1] / '.env')
    url = os.environ.get('DATABASE_URL')
    if not url:
        raise RuntimeError('DATABASE_URL missing from backend/.env')
    # Do not set READ ONLY: the search creates temporary tables and uses locks.
    with psycopg.connect(url, row_factory=dict_row) as conn:
        with conn.cursor() as cur:
            cur.execute('''SELECT * FROM "Data".find_nearest_neighbors(
                        %s::text,%s::text,%s::integer,%s::text,%s::integer,%s::text,%s::text,%s::text)
                        ORDER BY rank''', (start_id,start_type,n,target_type,max_hops,graph_method,weight_mode,adjustment_mode))
            return cur.fetchall()
