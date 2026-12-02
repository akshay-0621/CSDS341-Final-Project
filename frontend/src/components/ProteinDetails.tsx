import {
  ArrowLeft,
  Atom,
  Copy,
  Dna,
  ExternalLink,
  Network,
  Sparkles,
} from "lucide-react";
import { useEffect, useRef, useState } from "react";
import {
  getProtein,
  getProteinInteractions,
} from "../services/api";
import type {
  ProteinDetailsResponse,
  ProteinRelationshipsResponse,
} from "../types";
import { EmptyState, ErrorState, LoadingState, Pagination } from "./Common";

const INTERACTION_PAGE_SIZE = 15;
const numberFormat = new Intl.NumberFormat("en-US");

interface ProteinDetailsProps {
  accession: string;
  onBack: () => void;
  onOpenProtein: (accession: string) => void;
  onOpenDomain: (interproId: string) => void;
}

export default function ProteinDetails({
  accession,
  onBack,
  onOpenProtein,
  onOpenDomain,
}: ProteinDetailsProps) {
  const [record, setRecord] = useState<ProteinDetailsResponse | null>(null);
  const [loading, setLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);
  const [interactionOffset, setInteractionOffset] = useState(0);
  const [interactions, setInteractions] = useState<ProteinRelationshipsResponse | null>(null);
  const [interactionsLoading, setInteractionsLoading] = useState(true);
  const [interactionsError, setInteractionsError] = useState<string | null>(null);
  const [copied, setCopied] = useState(false);
  const recordRequestId = useRef(0);
  const interactionsRequestId = useRef(0);

  async function loadRecord() {
    const requestId = ++recordRequestId.current;
    setLoading(true);
    setError(null);
    try {
      const proteinResponse = await getProtein(accession);
      if (requestId === recordRequestId.current) {
        setRecord(proteinResponse);
      }
    } catch (caught) {
      if (requestId === recordRequestId.current) {
        setError(caught instanceof Error ? caught.message : "Unexpected API error");
      }
    } finally {
      if (requestId === recordRequestId.current) setLoading(false);
    }
  }

  async function loadInteractions() {
    const requestId = ++interactionsRequestId.current;
    setInteractionsLoading(true);
    setInteractionsError(null);
    try {
      const response = await getProteinInteractions(
        accession,
        INTERACTION_PAGE_SIZE,
        interactionOffset,
      );
      if (requestId === interactionsRequestId.current) setInteractions(response);
    } catch (caught) {
      if (requestId === interactionsRequestId.current) {
        setInteractionsError(caught instanceof Error ? caught.message : "Unexpected API error");
      }
    } finally {
      if (requestId === interactionsRequestId.current) setInteractionsLoading(false);
    }
  }

  useEffect(() => {
    setInteractionOffset(0);
    void loadRecord();
    return () => {
      recordRequestId.current += 1;
    };
  }, [accession]);

  useEffect(() => {
    void loadInteractions();
    return () => {
      interactionsRequestId.current += 1;
    };
  }, [accession, interactionOffset]);

  async function copySequence() {
    const sequence = record?.protein.sequence;
    if (!sequence) return;
    try {
      await navigator.clipboard.writeText(sequence);
      setCopied(true);
      window.setTimeout(() => setCopied(false), 1600);
    } catch {
      setCopied(false);
    }
  }

  if (loading) return <LoadingState label={`Loading ${accession} from Supabase…`} />;
  if (error) return <ErrorState message={error} onRetry={() => void loadRecord()} />;
  if (!record) return <EmptyState title="Protein not found" description="No record was returned for this accession." />;

  const protein = record.protein;
  return (
    <div className="content-stack">
      <button className="back-link" onClick={onBack} type="button">
        <ArrowLeft size={16} /> Back to protein explorer
      </button>

      <section className="protein-hero panel">
        <div className="protein-hero-icon"><Dna size={24} /></div>
        <div className="protein-hero-main">
          <div className="protein-identity-line">
            <span className="accession-pill">{protein.protein_id}</span>
            {protein.entry_name && <span className="entry-name">{protein.entry_name}</span>}
            {protein.protein_existence !== null && (
              <span className="existence-badge">Existence evidence {protein.protein_existence}</span>
            )}
          </div>
          <h2>{protein.protein_name || "Unnamed protein"}</h2>
          <p>
            {protein.gene_name ? `Gene ${protein.gene_name}` : "Gene symbol unavailable"}
            {protein.primary_gene_id ? ` · ${protein.primary_gene_id}` : ""}
          </p>
        </div>
        <div className="protein-hero-meta">
          <span>Sequence length</span>
          <strong>{protein.length === null ? "—" : `${numberFormat.format(protein.length)} aa`}</strong>
        </div>
      </section>

      <section className="detail-grid">
        <article className="panel detail-panel identifier-panel">
          <div className="panel-heading">
            <div className="heading-with-icon">
              <span className="heading-icon"><Dna size={17} /></span>
              <div><span className="eyebrow">RECORD</span><h2>Protein information</h2></div>
            </div>
          </div>
          <dl className="detail-list">
            <DetailItem label="UniProt accession" value={protein.protein_id} />
            <DetailItem label="Entry name" value={protein.entry_name} />
            <DetailItem label="Protein existence" value={protein.protein_existence} />
            <DetailItem
              label="Molecular weight"
              value={protein.molecular_weight === null ? null : `${numberFormat.format(protein.molecular_weight)} Da`}
            />
            <DetailItem label="CRC64" value={protein.crc64} />
            <DetailItem label="Organism" value={record.capabilities.organism ? "See source record" : "Not available in schema"} />
            <DetailItem
              label="Subcellular location"
              value={record.capabilities.subcellular_location ? "See source record" : "Not available in schema"}
            />
          </dl>
        </article>

        <article className="panel detail-panel">
          <div className="panel-heading">
            <div className="heading-with-icon">
              <span className="heading-icon purple"><Atom size={17} /></span>
              <div><span className="eyebrow">INTERPRO</span><h2>Associated domains</h2></div>
            </div>
            <span className="result-count">{record.domains.length}</span>
          </div>
          {record.domains.length === 0 ? (
            <EmptyState title="No linked domains" description="No Protein_Domain rows are associated with this protein." />
          ) : (
            <div className="chip-list">
              {record.domains.map((domain) => (
                <button
                  className="domain-chip"
                  key={domain.domain_id}
                  onClick={() => onOpenDomain(domain.domain_id)}
                  type="button"
                >
                  <span>{domain.domain_id}</span>
                  <strong>{domain.domain_name || domain.short_name || "Domain"}</strong>
                  <ExternalLink size={13} />
                </button>
              ))}
            </div>
          )}
        </article>
      </section>

      <section className="panel detail-panel sequence-panel">
        <div className="panel-heading">
          <div className="heading-with-icon">
            <span className="heading-icon green"><Dna size={17} /></span>
            <div><span className="eyebrow">SEQUENCE</span><h2>Protein sequence</h2></div>
          </div>
          {protein.sequence && (
            <button className="button button-secondary button-small" onClick={() => void copySequence()} type="button">
              <Copy size={14} /> {copied ? "Copied" : "Copy sequence"}
            </button>
          )}
        </div>
        {protein.sequence ? (
          <pre className="sequence-view">{protein.sequence.match(/.{1,60}/g)?.join("\n")}</pre>
        ) : (
          <EmptyState title="Sequence unavailable" description="This protein record has no sequence value." />
        )}
      </section>

      <section className="panel detail-panel">
        <div className="panel-heading">
          <div className="heading-with-icon">
            <span className="heading-icon blue"><Sparkles size={17} /></span>
            <div><span className="eyebrow">ANNOTATIONS</span><h2>Gene Ontology terms</h2></div>
          </div>
          <span className="result-count">{record.go_terms.length}</span>
        </div>
        {record.go_terms.length === 0 ? (
          <EmptyState title="No GO annotations" description="No Protein_GO relationship rows are associated with this protein." />
        ) : (
          <div className="go-term-grid">
            {record.go_terms.map((term) => (
              <div className="go-term-card" key={term.go_id}>
                <span className="go-category">{term.go_category || "GO term"}</span>
                <strong>{term.go_name || "Unnamed term"}</strong>
                <span className="go-id">{term.go_id}</span>
              </div>
            ))}
          </div>
        )}
      </section>

      <section className="detail-grid">
        <article className="panel detail-panel">
          <div className="panel-heading">
            <div className="heading-with-icon">
              <span className="heading-icon green"><Dna size={17} /></span>
              <div><span className="eyebrow">ENSEMBL</span><h2>Gene relationships</h2></div>
            </div>
            <span className="result-count">{record.genes.length}</span>
          </div>
          {record.genes.length === 0 ? (
            <EmptyState title="No linked genes" description="No gene mapping was found for this protein." />
          ) : (
            <div className="relationship-list">
              {record.genes.map((gene) => (
                <div className="relationship-row" key={gene.ensembl_gene_id}>
                  <div>
                    <strong>{gene.gene_name || "Gene symbol unavailable"}</strong>
                    <span>{gene.ensembl_gene_id}</span>
                  </div>
                  <small>{gene.gene_type || gene.chromosome || "Ensembl gene"}</small>
                </div>
              ))}
            </div>
          )}
        </article>

        <article className="panel detail-panel">
          <div className="panel-heading">
            <div className="heading-with-icon">
              <span className="heading-icon amber"><Network size={17} /></span>
              <div><span className="eyebrow">GENE–DISEASE LINKS</span><h2>Disease associations</h2></div>
            </div>
            <span className="result-count">{record.diseases.length}</span>
          </div>
          {record.diseases.length === 0 ? (
            <EmptyState title="No disease links" description="No linked gene-disease records were found for this protein." />
          ) : (
            <div className="relationship-list">
              {record.diseases.map((disease) => (
                <div className="relationship-row disease-row" key={`${disease.ensembl_gene_id}-${disease.disease_id}`}>
                  <div>
                    <strong>{disease.disease_name || disease.disease_id}</strong>
                    <span>{disease.disease_id} · {disease.gene_name || disease.ensembl_gene_id}</span>
                  </div>
                  <small>
                    {disease.association_score === null
                      ? "Score unavailable"
                      : `Score ${disease.association_score.toPrecision(3)}`}
                  </small>
                </div>
              ))}
            </div>
          )}
          <p className="section-footnote">Relationships are from the Data.Gene_Disease table.</p>
        </article>
      </section>

      <section className="panel detail-panel interaction-panel">
        <div className="panel-heading">
          <div className="heading-with-icon">
            <span className="heading-icon blue"><Network size={17} /></span>
            <div><span className="eyebrow">STRING</span><h2>Protein interactions</h2></div>
          </div>
          {interactions && !interactionsLoading && (
            <span className="result-count">{interactions.total_records.toLocaleString()} links</span>
          )}
        </div>
        {interactionsLoading ? (
          <LoadingState label="Loading STRING interaction records…" />
        ) : interactionsError ? (
          <ErrorState message={interactionsError} onRetry={() => void loadInteractions()} />
        ) : !interactions || interactions.data.length === 0 ? (
          <EmptyState title="No interaction records" description="No STRING interaction rows are linked to this protein." />
        ) : (
          <>
            <div className="interaction-list">
              {interactions.data.map((item) => (
                <button
                  className="interaction-row"
                  key={item.related_accession}
                  onClick={() => onOpenProtein(item.related_accession)}
                  type="button"
                >
                  <span className="interaction-protein">
                    <strong>{item.protein_name || item.related_accession}</strong>
                    <span>{item.related_accession}{item.entry_name ? ` · ${item.entry_name}` : ""}</span>
                  </span>
                  <span className="score-wrap">
                    <span className="score-label">Combined score</span>
                    <span className="score-value">{item.combined_score}</span>
                  </span>
                  <span className="interaction-open"><ExternalLink size={14} /></span>
                </button>
              ))}
            </div>
            <Pagination
              offset={interactionOffset}
              limit={INTERACTION_PAGE_SIZE}
              total={interactions.total_records}
              onPage={setInteractionOffset}
            />
          </>
        )}
      </section>

    </div>
  );
}

function DetailItem({ label, value }: { label: string; value: string | number | null }) {
  return (
    <div className="detail-item">
      <dt>{label}</dt>
      <dd>{value === null || value === "" ? "—" : value}</dd>
    </div>
  );
}