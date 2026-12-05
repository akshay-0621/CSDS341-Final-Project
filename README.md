# Protein Relationship Analyzer

CSDS 341 Fall 2026 protein database application.

#Links to our data : 
https://platform.opentargets.org/downloads
https://doi.org/10.1093/nar/gkaf1292
https://string-db.org/cgi/download?sessionId=bcbEqNusKHo9&species_text=Homo+sapiens&settings_expanded=1&min_download_score=900&filter_redundant_pairs=0&delimiter_type=txt - Use protein network data (full network, scored links between proteins)
https://www.uniprot.org/help/downloads (Use Reviewed (Swiss-Prot) XML download)
https://www.ebi.ac.uk/training/online/courses/ensembl-quick-tour/getting-data-from-ensembl/download-data-from-the-ensembl-browser/

#Link to our GitHub Repo - https://github.com/akshay-0621/CSDS341-Final-Project 

## Architecture

The React frontend calls the FastAPI backend. FastAPI loads `DATABASE_URL` from `backend/.env` and queries the Supabase PostgreSQL database using SQLAlchemy. The Vite development server proxies `/api` requests to FastAPI on `127.0.0.1:8000`.

Database credentials belong only in the backend environment. Do not place them in frontend variables or commit `backend/.env`.

The frontend never connects directly to PostgreSQL.

## Technology Stack

- **Frontend:** React, TypeScript, Vite
- **Backend:** Python, FastAPI, SQLAlchemy
- **Database:** PostgreSQL (Supabase)
        DATABASE_URL=postgresql://postgres.uelizkwryjqnxfevbtow:akshayiyer12345@aws-1-us-west-2.pooler.supabase.com:5432/postgres?sslmode=require

## Run Locally

### 1. Configure the database

Create a `backend/.env` file and add the project's Supabase PostgreSQL connection string:

```env
DATABASE_URL=your_supabase_postgresql_connection_string
```

Do not commit this file or share database credentials publicly.

### 2. Start the backend

Open a terminal in the project root:

```bash
cd backend
python -m pip install -r requirements.txt
python -m uvicorn app.main:app --reload --host 127.0.0.1 --port 8000
```

Keep this terminal running.

### 3. Start the frontend

Open a second terminal in the project root:

```bash
cd frontend
npm install
npm run dev
```

Keep this terminal running too.

### 4. Open the application

Open the following URL in your browser:

**http://localhost:5173**

### 5. Check the backend

- API health check: http://localhost:8000/api/health
- Interactive API documentation: http://localhost:8000/docs

## Application Features

- **Dashboard:** Displays database statistics and representative protein records.
- **Protein Explorer:** Search proteins by accession, gene, and protein name; inspect protein details and relationships.
- **Domain Explorer:** Search InterPro domains and view associated proteins.
- **Graph Explorer:** Explore relationships between entities using bounded graph traversal.
- **Global Search:** Search across supported entity types, including proteins, domains, genes, diseases, and GO terms.

## Troubleshooting

- **Database connection error:** Verify that `backend/.env` contains the correct `DATABASE_URL`.
- **Missing Python packages:** Run `python -m pip install -r requirements.txt` from the backend directory.
- **Frontend cannot connect:** Make sure the backend is running on port 8000.
- **Port already in use:** Check whether another server is already running before starting another instance.

## Stopping the Application

Press `Control + C` in each terminal running the backend and frontend to stop the servers.

---

**Note:** The application requires access to the project's Supabase PostgreSQL database. Cloning the repository does not provide database credentials.