# Protein Relationship Analyzer

CSDS 341 Fall 2026 protein database application.

## Architecture

The React frontend calls the existing FastAPI backend. FastAPI loads `DATABASE_URL`
from `backend/.env` and queries the existing Supabase PostgreSQL database using
SQLAlchemy. The Vite development server proxies `/api` requests to FastAPI on
`127.0.0.1:8000`. Database credentials belong only in the backend environment;
do not place them in frontend variables or commit `backend/.env`.

All 11 tables in the current `Data` schema have RLS enabled and no table policies.
The existing backend database role has `SELECT` access and bypasses RLS, which is
why server-side queries work; the frontend never connects to PostgreSQL directly.
Keep this connection server-only. If changing the database role or deploying to a
different environment, configure a least-privilege read-only role and appropriate
read policies rather than disabling RLS.

## Run locally

Set `DATABASE_URL` in the ignored `backend/.env` file to the project's Supabase
PostgreSQL connection string. Then start the backend:

```bash
cd backend
python -m pip install -r requirements.txt
python -m uvicorn app.main:app --reload
```

Using `python -m uvicorn` ensures the server uses the same Python environment
where `python -m pip` installed the backend dependencies.

In another terminal, start the frontend:

```bash
cd frontend
npm install
npm run dev
```

Open <http://localhost:5173>. Check <http://localhost:8000/api/health> to verify
that FastAPI can reach Supabase. The frontend displays an API error if the backend
or database is unavailable; it does not substitute sample records.

## Database-backed features

- Dashboard statistics and representative protein records.
- Paginated protein search by accession, gene, and protein name.
- Protein sequence, gene, domain, GO, disease-link, and interaction details.
- InterPro domain search and linked protein records.
- Global search across proteins, domains, genes, disease records, and GO terms.

The API uses the existing `Data` schema and its current tables. The live schema
does not contain protein feature, organism, or subcellular-location fields; these
are reported as unavailable rather than inferred or mocked.
