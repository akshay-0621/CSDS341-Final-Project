import { useEffect, useState, type FormEvent } from "react";
import { ArrowRight, Search } from "lucide-react";
import { getHealth } from "./services/api";
import Dashboard from "./components/Dashboard";
import DomainViewer from "./components/DomainViewer";
import GlobalSearch from "./components/GlobalSearch";
import ProteinDetails from "./components/ProteinDetails";
import ProteinExplorer from "./components/ProteinExplorer";
import Sidebar from "./components/Sidebar";
import type { Page } from "./types";
import GraphExplorer from "./components/GraphExplorer";

const pageCopy: Record<Page, { title: string; subtitle: string }> = {
  dashboard: {
    title: "Database overview",
    subtitle: "A live view of records and relationships in your protein database.",
  },
  proteins: {
    title: "Protein explorer",
    subtitle: "Search the proteins and annotations currently available in the database.",
  },
  domains: {
    title: "Domain explorer",
    subtitle: "Browse InterPro domains and the proteins linked to each one.",
  },
  search: {
    title: "Search all records",
    subtitle: "Search across protein, domain, gene, disease and GO term records.",
  },
  graph: {
  title: "Graph Explorer",
  subtitle: "Explore connections between proteins, genes, domains, diseases and GO terms.",
},
};

export default function App() {
  const [page, setPage] = useState<Page>("dashboard");
  const [selectedProtein, setSelectedProtein] = useState<string | null>(null);
  const [selectedDomain, setSelectedDomain] = useState<string | undefined>();
  const [searchText, setSearchText] = useState("");
  const [connection, setConnection] = useState<"checking" | "connected" | "offline">("checking");
  const copy = pageCopy[page];

  useEffect(() => {
    let active = true;
    getHealth()
      .then(() => {
        if (active) setConnection("connected");
      })
      .catch(() => {
        if (active) setConnection("offline");
      });
    return () => {
      active = false;
    };
  }, []);

  function navigate(nextPage: Page) {
    setPage(nextPage);
    setSelectedProtein(null);
  }

  function openProtein(accession: string) {
    setSelectedProtein(accession);
  }

  function openDomain(interproId: string) {
    setSelectedProtein(null);
    setSelectedDomain(interproId);
    setPage("domains");
  }

  function submitGlobalSearch(event: FormEvent<HTMLFormElement>) {
    event.preventDefault();
    setSelectedProtein(null);
    setPage("search");
  }

  return (
    <div className="app-shell">
      <Sidebar
        page={selectedProtein ? "proteins" : page}
        onNavigate={navigate}
        connection={connection}
      />
      <main className="main-shell">
        <header className="topbar">
          <div className="topbar-brand">
            <span className="eyebrow">CSDS 341 · FALL 2026</span>
            <span className="database-status">
              <span className={`status-dot ${connection}`} />
              {connection === "connected"
                ? "Supabase connected"
                : connection === "offline"
                  ? "API unavailable"
                  : "Checking API"}
            </span>
          </div>
          <form className="global-search" onSubmit={submitGlobalSearch}>
            <Search size={17} aria-hidden="true" />
            <input
              aria-label="Search all database records"
              placeholder="Search proteins, domains, genes…"
              value={searchText}
              onChange={(event) => setSearchText(event.target.value)}
            />
            <button type="submit" aria-label="Run global search">
              <ArrowRight size={16} />
            </button>
          </form>
        </header>

        <div className="page-content">
          <div className="page-heading">
            <div>
              <div className="eyebrow">BIOLOGICAL DATA PLATFORM</div>
              <h1>{selectedProtein ? "Protein record" : copy.title}</h1>
              <p>
                {selectedProtein
                  ? `Explore verified annotations and relationships for ${selectedProtein}.`
                  : copy.subtitle}
              </p>
            </div>
          </div>

          {selectedProtein ? (
            <ProteinDetails
              accession={selectedProtein}
              onBack={() => setSelectedProtein(null)}
              onOpenProtein={openProtein}
              onOpenDomain={openDomain}
            />
          ) : page === "dashboard" ? (
            <Dashboard onOpenProtein={openProtein} onNavigate={navigate} />
          ) : page === "proteins" ? (
            <ProteinExplorer onOpenProtein={openProtein} />
          ) : page === "domains" ? (
            <DomainViewer
              initialDomainId={selectedDomain}
              onOpenProtein={openProtein}
            />
          ) : page === "graph" ? (
            <GraphExplorer />
          ) : (
            <GlobalSearch
              query={searchText}
              onOpenProtein={openProtein}
              onOpenDomain={openDomain}
            />
          )}
          <footer className="page-footer">
            <span>Protein Relationship Analyzer</span>
            <span>Live records served by FastAPI · Supabase PostgreSQL</span>
          </footer>
        </div>
      </main>
    </div>
  );
}