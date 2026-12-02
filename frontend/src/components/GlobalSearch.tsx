import { Atom, Dna, Search, Sparkles } from "lucide-react";
import { useEffect, useState, type ReactNode } from "react";
import { globalSearch } from "../services/api";
import type { GlobalSearchResponse } from "../types";
import { EmptyState, ErrorState, LoadingState } from "./Common";

interface GlobalSearchProps {
  query: string;
  onOpenProtein: (accession: string) => void;
  onOpenDomain: (interproId: string) => void;
}

export default function GlobalSearch({
  query,
  onOpenProtein,
  onOpenDomain,
}: GlobalSearchProps) {
  const [results, setResults] = useState<GlobalSearchResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    const term = query.trim();
    if (!term) {
      setResults(null);
      setError(null);
      setLoading(false);
      return;
    }

    let active = true;
    setResults(null);
    setLoading(true);
    setError(null);
    const timer = window.setTimeout(async () => {
      try {
        const response = await globalSearch(term);
        if (active) setResults(response);
      } catch (caught) {
        if (active) setError(caught instanceof Error ? caught.message : "Unexpected API error");
      } finally {
        if (active) setLoading(false);
      }
    }, 250);
    return () => {
      active = false;
      window.clearTimeout(timer);
    };
  }, [query]);

  const total = results
    ? results.proteins.length
      + results.domains.length
      + results.genes.length
      + results.diseases.length
      + results.go_terms.length
    : 0;

  return (
    <div className="content-stack">
      <section className="search-summary panel">
        <span className="search-summary-icon"><Search size={20} /></span>
        <div>
          <span className="eyebrow">DATABASE-WIDE LOOKUP</span>
          <h2>{query.trim() ? `Results for “${query.trim()}”` : "Search all biological records"}</h2>
          <p>Search proteins, InterPro domains, Ensembl genes, disease records and GO terms.</p>
        </div>
        {results && !loading && <span className="result-count">{total} shown</span>}
      </section>

      {loading ? (
        <LoadingState label="Searching database records…" />
      ) : error ? (
        <ErrorState message={error} />
      ) : !query.trim() ? (
        <EmptyState
          title="Enter a search term"
          description="Use the global search field above to search across supported database entities."
        />
      ) : !results || total === 0 ? (
        <EmptyState
          title="No matching records"
          description="Try a protein accession, gene symbol, InterPro ID, domain name or disease name."
        />
      ) : (
        <div className="global-results-grid">
          {results.proteins.length > 0 && (
            <ResultGroup title="Proteins" count={results.proteins.length}>
              {results.proteins.map((protein) => (
                <button
                  className="global-result"
                  key={protein.protein_id}
                  onClick={() => onOpenProtein(protein.protein_id)}
                  type="button"
                >
                  <span className="result-icon blue"><Dna size={16} /></span>
                  <span className="global-result-copy">
                    <strong>{protein.protein_name || protein.protein_id}</strong>
                    <small>{protein.protein_id}{protein.entry_name ? ` · ${protein.entry_name}` : ""}</small>
                  </span>
                </button>
              ))}
            </ResultGroup>
          )}
          {results.domains.length > 0 && (
            <ResultGroup title="InterPro domains" count={results.domains.length}>
              {results.domains.map((domain) => (
                <button
                  className="global-result"
                  key={domain.domain_id}
                  onClick={() => onOpenDomain(domain.domain_id)}
                  type="button"
                >
                  <span className="result-icon purple"><Atom size={16} /></span>
                  <span className="global-result-copy">
                    <strong>{domain.domain_name || domain.short_name || domain.domain_id}</strong>
                    <small>{domain.domain_id}{domain.short_name ? ` · ${domain.short_name}` : ""}</small>
                  </span>
                </button>
              ))}
            </ResultGroup>
          )}
          {results.go_terms.length > 0 && (
            <ResultGroup title="Gene Ontology terms" count={results.go_terms.length}>
              {results.go_terms.map((term) => (
                <div className="global-result static-result" key={term.go_id}>
                  <span className="result-icon blue"><Sparkles size={16} /></span>
                  <span className="global-result-copy">
                    <strong>{term.go_name || term.go_id}</strong>
                    <small>{term.go_id}{term.go_category ? ` · ${term.go_category}` : ""}</small>
                  </span>
                </div>
              ))}
            </ResultGroup>
          )}
          {results.genes.length > 0 && (
            <ResultGroup title="Ensembl genes" count={results.genes.length}>
              {results.genes.map((gene) => (
                <div className="global-result static-result" key={gene.ensembl_gene_id}>
                  <span className="result-icon green"><Dna size={16} /></span>
                  <span className="global-result-copy">
                    <strong>{gene.gene_name || gene.ensembl_gene_id}</strong>
                    <small>{gene.ensembl_gene_id}</small>
                  </span>
                </div>
              ))}
            </ResultGroup>
          )}
          {results.diseases.length > 0 && (
            <ResultGroup title="Disease records" count={results.diseases.length}>
              {results.diseases.map((disease) => (
                <div className="global-result static-result" key={disease.disease_id}>
                  <span className="result-icon amber"><span className="disease-symbol">+</span></span>
                  <span className="global-result-copy">
                    <strong>{disease.disease_name || disease.disease_id}</strong>
                    <small>{disease.disease_id}</small>
                  </span>
                </div>
              ))}
            </ResultGroup>
          )}
        </div>
      )}
      <div className="data-note">
        <span className="data-note-mark">i</span>
        <span>Each category shows up to six matching rows from its corresponding live database table.</span>
      </div>
    </div>
  );
}

function ResultGroup({
  title,
  count,
  children,
}: {
  title: string;
  count: number;
  children: ReactNode;
}) {
  return (
    <section className="panel result-group">
      <div className="result-group-heading">
        <h2>{title}</h2>
        <span>{count}</span>
      </div>
      <div>{children}</div>
    </section>
  );
}
