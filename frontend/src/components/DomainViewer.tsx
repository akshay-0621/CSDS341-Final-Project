import { Atom, Search } from "lucide-react";
import { useEffect, useRef, useState, type FormEvent } from "react";
import { getDomainProteins, searchDomains } from "../services/api";
import type { Domain, DomainProteinsResponse, PageResponse } from "../types";
import { EmptyState, ErrorState, LoadingState, Pagination } from "./Common";

const PAGE_SIZE = 25;

interface DomainViewerProps {
  initialDomainId?: string;
  onOpenProtein: (accession: string) => void;
}

export default function DomainViewer({
  initialDomainId,
  onOpenProtein,
}: DomainViewerProps) {
  const [query, setQuery] = useState("");
  const [appliedQuery, setAppliedQuery] = useState("");
  const [domainOffset, setDomainOffset] = useState(0);
  const [domains, setDomains] = useState<PageResponse<Domain> | null>(null);
  const [domainLoading, setDomainLoading] = useState(true);
  const [domainError, setDomainError] = useState<string | null>(null);
  const [selectedId, setSelectedId] = useState<string | undefined>(initialDomainId);
  const [proteinOffset, setProteinOffset] = useState(0);
  const [members, setMembers] = useState<DomainProteinsResponse | null>(null);
  const [membersLoading, setMembersLoading] = useState(false);
  const [membersError, setMembersError] = useState<string | null>(null);
  const domainRequestId = useRef(0);
  const memberRequestId = useRef(0);

  async function loadDomains() {
    const requestId = ++domainRequestId.current;
    setDomainLoading(true);
    setDomainError(null);
    try {
      const response = await searchDomains(appliedQuery, PAGE_SIZE, domainOffset);
      if (requestId === domainRequestId.current) setDomains(response);
    } catch (caught) {
      if (requestId === domainRequestId.current) {
        setDomainError(caught instanceof Error ? caught.message : "Unexpected API error");
      }
    } finally {
      if (requestId === domainRequestId.current) setDomainLoading(false);
    }
  }

  async function loadMembers() {
    const requestId = ++memberRequestId.current;
    if (!selectedId) {
      setMembers(null);
      setMembersLoading(false);
      return;
    }
    setMembersLoading(true);
    setMembersError(null);
    try {
      const response = await getDomainProteins(selectedId, PAGE_SIZE, proteinOffset);
      if (requestId === memberRequestId.current) setMembers(response);
    } catch (caught) {
      if (requestId === memberRequestId.current) {
        setMembersError(caught instanceof Error ? caught.message : "Unexpected API error");
      }
    } finally {
      if (requestId === memberRequestId.current) setMembersLoading(false);
    }
  }

  useEffect(() => {
    void loadDomains();
    return () => {
      domainRequestId.current += 1;
    };
  }, [appliedQuery, domainOffset]);

  useEffect(() => {
    if (initialDomainId) {
      setSelectedId(initialDomainId);
      setProteinOffset(0);
    }
  }, [initialDomainId]);

  useEffect(() => {
    void loadMembers();
    return () => {
      memberRequestId.current += 1;
    };
  }, [selectedId, proteinOffset]);

  function submit(event: FormEvent<HTMLFormElement>) {
    event.preventDefault();
    setDomainOffset(0);
    setAppliedQuery(query.trim());
  }

  function chooseDomain(domainId: string) {
    setSelectedId(domainId);
    setProteinOffset(0);
  }

  return (
    <div className="content-stack">
      <section className="panel domain-search-panel">
        <div className="panel-heading">
          <div className="heading-with-icon">
            <span className="heading-icon purple"><Atom size={18} /></span>
            <div>
              <span className="eyebrow">INTERPRO CATALOG</span>
              <h2>Search domains</h2>
            </div>
          </div>
          <span className="panel-note">InterPro ID or domain name</span>
        </div>
        <form className="domain-search-form" onSubmit={submit}>
          <div className="search-field">
            <Search size={17} />
            <input
              aria-label="Search domains by InterPro ID or name"
              placeholder="Try IPR000001 or Kringle"
              value={query}
              onChange={(event) => setQuery(event.target.value)}
            />
          </div>
          <button className="button button-primary" type="submit">Search domains</button>
        </form>
      </section>

      <div className="domain-layout">
        <section className="panel domain-list-panel">
          <div className="panel-heading compact-heading">
            <div>
              <span className="eyebrow">DOMAIN RECORDS</span>
              <h2>Results</h2>
            </div>
            {domains && !domainLoading && (
              <span className="result-count">{domains.total_records.toLocaleString()}</span>
            )}
          </div>
          {domainLoading ? (
            <LoadingState label="Searching domains…" />
          ) : domainError ? (
            <ErrorState message={domainError} onRetry={() => void loadDomains()} />
          ) : !domains || domains.data.length === 0 ? (
            <EmptyState title="No domains found" description="Try an InterPro identifier or a broader name." />
          ) : (
            <>
              <div className="domain-results">
                {domains.data.map((domain) => (
                  <button
                    className={`domain-result${selectedId === domain.domain_id ? " selected" : ""}`}
                    key={domain.domain_id}
                    onClick={() => chooseDomain(domain.domain_id)}
                    type="button"
                  >
                    <span className="domain-result-mark"><Atom size={16} /></span>
                    <span className="domain-result-text">
                      <strong>{domain.domain_name || domain.short_name || "Unnamed domain"}</strong>
                      <span>{domain.domain_id}{domain.domain_type ? ` · ${domain.domain_type}` : ""}</span>
                    </span>
                    {selectedId === domain.domain_id && <span className="selected-indicator" />}
                  </button>
                ))}
              </div>
              <Pagination
                offset={domainOffset}
                limit={PAGE_SIZE}
                total={domains.total_records}
                onPage={setDomainOffset}
              />
            </>
          )}
        </section>

        <section className="panel domain-members-panel">
          {membersLoading ? (
            <LoadingState label="Loading linked proteins…" />
          ) : membersError ? (
            <ErrorState message={membersError} onRetry={() => void loadMembers()} />
          ) : !selectedId || !members ? (
            <div className="domain-placeholder">
              <span className="domain-placeholder-icon"><Atom size={22} /></span>
              <h2>Select a domain</h2>
              <p>Choose an InterPro record to inspect its database-linked proteins.</p>
            </div>
          ) : (
            <DomainMembers
              result={members}
              offset={proteinOffset}
              onPage={setProteinOffset}
              onOpenProtein={onOpenProtein}
            />
          )}
        </section>
      </div>
    </div>
  );
}

function DomainMembers({
  result,
  offset,
  onPage,
  onOpenProtein,
}: {
  result: DomainProteinsResponse;
  offset: number;
  onPage: (offset: number) => void;
  onOpenProtein: (accession: string) => void;
}) {
  const domain = result.domain;
  return (
    <>
      <div className="domain-detail-heading">
        <span className="domain-detail-icon"><Atom size={18} /></span>
        <div>
          <span className="eyebrow">{domain.domain_id}</span>
          <h2>{domain.domain_name || domain.short_name || "Domain"}</h2>
          <p>
            {domain.domain_type || "InterPro domain"}
            {domain.short_name && domain.short_name !== domain.domain_name ? ` · ${domain.short_name}` : ""}
          </p>
        </div>
      </div>
      {domain.description && <p className="domain-description">{domain.description}</p>}
      <div className="members-caption">
        <span>Proteins linked in this database</span>
        <strong>{result.total_records.toLocaleString()}</strong>
      </div>
      {result.data.length === 0 ? (
        <EmptyState title="No linked proteins" description="No Protein_Domain records point to this domain." />
      ) : (
        <div className="domain-member-list">
          {result.data.map((protein) => (
            <button
              className="domain-member-row"
              key={protein.protein_id}
              onClick={() => onOpenProtein(protein.protein_id)}
              type="button"
            >
              <span className="member-accession">{protein.protein_id}</span>
              <span className="member-name">{protein.protein_name || protein.entry_name || "Protein record"}</span>
              <span className="member-gene">{protein.gene_name || "—"}</span>
            </button>
          ))}
        </div>
      )}
      <Pagination
        offset={offset}
        limit={PAGE_SIZE}
        total={result.total_records}
        onPage={onPage}
      />
    </>
  );
}