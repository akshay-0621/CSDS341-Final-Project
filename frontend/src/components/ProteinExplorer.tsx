import { Dna, Search, SlidersHorizontal } from "lucide-react";
import { useEffect, useRef, useState, type FormEvent } from "react";
import { searchProteins, type ProteinFilters } from "../services/api";
import type { PageResponse, ProteinSummary } from "../types";
import { EmptyState, ErrorState, LoadingState, Pagination } from "./Common";

interface ProteinExplorerProps {
  onOpenProtein: (accession: string) => void;
}

const PAGE_SIZE = 25;

export default function ProteinExplorer({ onOpenProtein }: ProteinExplorerProps) {
  const [draft, setDraft] = useState<ProteinFilters>({});
  const [filters, setFilters] = useState<ProteinFilters>({});
  const [offset, setOffset] = useState(0);
  const [result, setResult] = useState<PageResponse<ProteinSummary> | null>(null);
  const [loading, setLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);
  const requestId = useRef(0);

  async function load() {
    const currentRequest = ++requestId.current;
    setLoading(true);
    setError(null);
    try {
      const response = await searchProteins(filters, PAGE_SIZE, offset);
      if (currentRequest === requestId.current) setResult(response);
    } catch (caught) {
      if (currentRequest === requestId.current) {
        setError(caught instanceof Error ? caught.message : "Unexpected API error");
      }
    } finally {
      if (currentRequest === requestId.current) setLoading(false);
    }
  }

  useEffect(() => {
    void load();
    return () => {
      requestId.current += 1;
    };
  }, [filters, offset]);

  function submit(event: FormEvent<HTMLFormElement>) {
    event.preventDefault();
    setOffset(0);
    setFilters({ ...draft });
  }

  function clearFilters() {
    setDraft({});
    setOffset(0);
    setFilters({});
  }

  return (
    <div className="content-stack">
      <section className="panel filter-panel">
        <div className="panel-heading">
          <div className="heading-with-icon">
            <span className="heading-icon"><SlidersHorizontal size={17} /></span>
            <div>
              <span className="eyebrow">FILTER RECORDS</span>
              <h2>Find a protein</h2>
            </div>
          </div>
          <button className="text-button" onClick={clearFilters} type="button">Clear filters</button>
        </div>
        <form className="filter-grid" onSubmit={submit}>
          <label className="field">
            <span>Gene name or Ensembl ID</span>
            <input
              placeholder="e.g. TP53"
              value={draft.gene ?? ""}
              onChange={(event) => setDraft({ ...draft, gene: event.target.value })}
            />
          </label>
          <label className="field">
            <span>UniProt accession</span>
            <input
              placeholder="e.g. P04637"
              value={draft.accession ?? ""}
              onChange={(event) => setDraft({ ...draft, accession: event.target.value })}
            />
          </label>
          <label className="field">
            <span>Protein name</span>
            <input
              placeholder="Search protein names"
              value={draft.name ?? ""}
              onChange={(event) => setDraft({ ...draft, name: event.target.value })}
            />
          </label>
          <label className="field field-unavailable">
            <span>Organism <small>not in schema</small></span>
            <input disabled placeholder="Organism records unavailable" />
          </label>
          <div className="filter-actions">
            <button className="button button-primary" type="submit">
              <Search size={16} /> Search proteins
            </button>
          </div>
        </form>
      </section>

      <section className="panel table-panel">
        <div className="panel-heading table-heading">
          <div>
            <span className="eyebrow">UNIPROT RECORDS</span>
            <h2>Protein results</h2>
          </div>
          {result && !loading && (
            <span className="result-count">{result.total_records.toLocaleString()} matches</span>
          )}
        </div>
        {loading ? (
          <LoadingState label="Searching protein records…" />
        ) : error ? (
          <ErrorState message={error} onRetry={() => void load()} />
        ) : !result || result.data.length === 0 ? (
          <EmptyState
            title="No matching proteins"
            description="Try a different accession, gene identifier or protein name."
          />
        ) : (
          <>
            <div className="table-scroll">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>Accession</th>
                    <th>Protein name</th>
                    <th>Gene</th>
                    <th>Organism</th>
                    <th>Length</th>
                    <th>GO annotations</th>
                  </tr>
                </thead>
                <tbody>
                  {result.data.map((protein) => (
                    <tr key={protein.protein_id}>
                      <td>
                        <button
                          className="table-link accession-link"
                          onClick={() => onOpenProtein(protein.protein_id)}
                          type="button"
                        >
                          <Dna size={14} /> {protein.protein_id}
                        </button>
                        {protein.entry_name && <span className="sub-cell">{protein.entry_name}</span>}
                      </td>
                      <td className="protein-name-cell">{protein.protein_name || "—"}</td>
                      <td>
                        {protein.gene_name || "—"}
                        {protein.primary_gene_id && <span className="sub-cell">{protein.primary_gene_id}</span>}
                      </td>
                      <td><span className="muted-value">Not available</span></td>
                      <td>{protein.length === null ? "—" : `${protein.length.toLocaleString()} aa`}</td>
                      <td className="annotation-cell" title={protein.function ?? undefined}>
                        {protein.function || <span className="muted-value">No GO terms</span>}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
            <Pagination
              offset={offset}
              limit={PAGE_SIZE}
              total={result.total_records}
              onPage={setOffset}
            />
          </>
        )}
      </section>
      <div className="data-note">
        <span className="data-note-mark">i</span>
        <span>
          Protein summaries show up to six actual linked GO term names. Organism
          and subcellular location are not present in the loaded schema.
        </span>
      </div>
    </div>
  );
}