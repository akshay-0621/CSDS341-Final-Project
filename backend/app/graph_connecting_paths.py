"""Score-ranked distinct biological connecting paths."""
import os
from pathlib import Path
TYPES={'protein','gene','disease','domain','go_term'}
WEIGHT_MODES=('original','inverse-degree','normalized')
ADJUSTMENT_MODES=('none','schema','neighborhood')
QUERY='''SELECT * FROM "Data".find_connecting_paths(%s::text,%s::text,%s::text,%s::text,%s::integer,%s::integer,%s::text,%s::text,%s::text) ORDER BY rank'''

def validate(start_id,start_type,end_id,end_type,n,max_hops,graph_method,weight_mode,adjustment_mode):
    if not all(isinstance(i,str) and i.strip() for i in (start_id,end_id)):raise ValueError('Both IDs required')
    if start_type not in TYPES or end_type not in TYPES:raise ValueError('Invalid entity type')
    if (start_type,start_id)==(end_type,end_id):raise ValueError('Endpoints must differ')
    if type(n) is not int or not 1<=n<=2147483647 or type(max_hops) is not int or not 1<=max_hops<=8:raise ValueError('Positive n and 1–8 max_hops required')
    if graph_method not in ('A','B') or weight_mode not in WEIGHT_MODES or adjustment_mode not in ADJUSTMENT_MODES:raise ValueError('Invalid graph or scoring mode')

def find_connecting_paths(start_id: str,start_type: str,end_id: str,end_type: str,n: int=5,max_hops: int=3,graph_method: str='B',weight_mode: str='original',adjustment_mode: str='none')->list[dict]:
    """Return up to n distinct simple paths, highest product first; ties: shorter, then edge sequence."""
    args=(start_id,start_type,end_id,end_type,n,max_hops,graph_method,weight_mode,adjustment_mode)
    validate(*args)
    import psycopg
    from psycopg.rows import dict_row
    from dotenv import load_dotenv
    load_dotenv(Path(__file__).resolve().parents[1]/'.env')
    url=os.getenv('DATABASE_URL')
    if not url:raise RuntimeError('DATABASE_URL missing from backend/.env')
    with psycopg.connect(url,row_factory=dict_row) as conn,conn.cursor() as cur:
        cur.execute(QUERY,args);return cur.fetchall()
