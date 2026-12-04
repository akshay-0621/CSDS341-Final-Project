"""Unweighted, explicit relationship-path queries; no changes to existing searches."""
from pathlib import Path
import os

RELATIONSHIPS = {
    'protein_gene': ('protein','gene'), 'protein_domain': ('protein','domain'),
    'protein_go': ('protein','go_term'), 'domain_go': ('domain','go_term'),
    'gene_disease': ('gene','disease'), 'interaction': ('protein','protein'),
}
ENTITY_TYPES = {'protein','gene','disease','domain','go_term'}


def validate_patterns(start_type, relationship_paths):
    if not isinstance(start_type,str) or start_type not in ENTITY_TYPES:
        raise ValueError('Invalid start type')
    if not isinstance(relationship_paths, (list,tuple)) or not 1 <= len(relationship_paths) <= 16:
        raise ValueError('Provide 1 to 16 relationship paths (nested lists)')
    final = None
    patterns = []
    for pattern in relationship_paths:
        if not isinstance(pattern,(list,tuple)) or not 1 <= len(pattern) <= 8:
            raise ValueError('Each relationship path must have 1 to 8 edges')
        current = start_type
        for relation in pattern:
            if not isinstance(relation,str) or relation not in RELATIONSHIPS:
                raise ValueError(f'Unknown relationship: {relation!r}')
            a,b = RELATIONSHIPS[relation]
            if current == a: current = b
            elif current == b: current = a
            else: raise ValueError(f'{relation} cannot leave {current}')
        if final is not None and current != final:
            raise ValueError('All patterns must end at the same entity type')
        final = current
        patterns.append(list(pattern))
    return patterns, final


def find_relationship_paths(start_id: str, start_type: str,
                            relationship_paths: list[list[str]], combine: str = 'all',
                            graph_method: str = 'B', allow_start_revisit: bool = False) -> list[dict]:
    """Return all matching endpoints and one deterministic witness per matched pattern.

    combine='all' intersects endpoints; 'any' unions them. No weighting or ranking.
    By default the starting entity cannot be revisited at any later position;
    other entities may repeat. This is exact fixed-length walk matching, not
    enumeration of all simple paths. All patterns must end in the same type.
    """
    if not isinstance(start_id,str) or not start_id.strip(): raise ValueError('Provide a start ID')
    patterns,_ = validate_patterns(start_type,relationship_paths)
    if combine not in ('all','any'): raise ValueError('combine must be all or any')
    if graph_method not in ('A','B'): raise ValueError('graph_method must be A or B')
    if type(allow_start_revisit) is not bool: raise ValueError('allow_start_revisit must be boolean')
    import psycopg
    from psycopg.rows import dict_row
    from psycopg.types.json import Jsonb
    from dotenv import load_dotenv
    load_dotenv(Path(__file__).resolve().parents[1]/'.env')
    url=os.getenv('DATABASE_URL')
    if not url: raise RuntimeError('DATABASE_URL missing from backend/.env')
    with psycopg.connect(url,row_factory=dict_row) as conn, conn.cursor() as cur:
        cur.execute('''SELECT * FROM "Data".find_relationship_paths(%s::text,%s::text,%s::jsonb,%s::text,%s::text,%s::boolean)
                       ORDER BY entity_id COLLATE "C"''',(start_id,start_type,Jsonb(patterns),combine,graph_method,allow_start_revisit))
        return cur.fetchall()
