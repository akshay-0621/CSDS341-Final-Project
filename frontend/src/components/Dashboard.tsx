import { ArrowRight, Atom, Dna, Network } from "lucide-react";
import { useEffect, useState } from "react";
import { getDashboardStats } from "../services/api";
import type { DashboardStats, Page } from "../types";
import { EmptyState, ErrorState, LoadingState } from "./Common";

interface DashboardProps {
  onOpenProtein: (accession: string) => void;
  onNavigate: (page: Page) => void;
}

const numberFormat = new Intl.NumberFormat("en-US");

export default function Dashboard({ onOpenProtein, onNavigate }: DashboardProps) {
  const [stats, setStats] = useState<DashboardStats | null>(null);
  const [loading, setLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);

  async function loadStats() {
    setLoading(true);
    setError(null);
    try {
      setStats(await getDashboardStats());
    } catch (caught) {
      setError(caught instanceof Error ? caught.message : "Unexpected API error");
    } finally {
      setLoading(false);
    }
  }

  useEffect(() => {
    void loadStats();
  }, []);

  if (loading) return <LoadingState label="Calculating live database statistics…" />;
  if (error) return <ErrorState message={error} onRetry={() => void loadStats()} />;
  if (!stats) return <EmptyState title="No statistics available" description="The API returned no dashboard data." />;

  const metrics = [
    {
      label: "Protein records",
      value: numberFormat.format(stats.total_proteins),
      caption: "UniProt accessions",
      icon: Dna,
      className: "metric-blue",
    },
    {
      label: "InterPro domains",
      value: numberFormat.format(stats.total_domains),
      caption: "Domain records",
      icon: Atom,
      className: "metric-purple",
    },
    {
      label: "Interacting proteins",
      value: numberFormat.format(stats.interacting_proteins),
      caption: "Distinct proteins in STRING links",
      icon: Network,
      className: "metric-green",
    },
  ];

  return (
    <div className="dashboard-stack">
      <section className="welcome-panel">
        <div className="welcome-copy">
          <span className="welcome-kicker">DATABASE CONNECTED</span>
          <h2>Explore the biology behind each protein.</h2>
          <p>
            Search live protein, domain, gene and disease records, then follow their
            verified relationships across the database.
          </p>
          <button className="button button-light" onClick={() => onNavigate("proteins")}>
            Explore proteins <ArrowRight size={16} />
          </button>
        </div>
        <div className="welcome-orbit" aria-hidden="true">
          <span className="orbit orbit-one" />
          <span className="orbit orbit-two" />
          <span className="orbit-center"><Dna size={30} /></span>
          <span className="orbit-node node-one" />
          <span className="orbit-node node-two" />
          <span className="orbit-node node-three" />
        </div>
      </section>

      <section className="metric-grid" aria-label="Database statistics">
        {metrics.map(({ label, value, caption, icon: Icon, className }) => (
          <article className="metric-card" key={label}>
            <div className={`metric-icon ${className}`}><Icon size={19} /></div>
            <div className="metric-value">{value}</div>
            <div className="metric-label">{label}</div>
            <div className="metric-caption">{caption}</div>
          </article>
        ))}
      </section>

      <section className="dashboard-columns">
        <article className="panel dataset-panel">
          <div className="panel-heading">
            <div>
              <span className="eyebrow">DATABASE CONTENT</span>
              <h2>Dataset overview</h2>
            </div>
            <span className="panel-note">Live record counts</span>
          </div>
          <div className="dataset-list">
            {stats.datasets.map((dataset) => (
              <div className="dataset-row" key={dataset.name}>
                <span className="dataset-dot" />
                <span className="dataset-name">{dataset.name}</span>
                <span className="dataset-count">{numberFormat.format(dataset.records)}</span>
              </div>
            ))}
          </div>
        </article>

        <article className="panel representative-panel">
          <div className="panel-heading">
            <div>
              <span className="eyebrow">REPRESENTATIVE DATABASE RECORDS</span>
              <h2>Example proteins</h2>
            </div>
            <button className="text-button" onClick={() => onNavigate("proteins")}>
              Browse all <ArrowRight size={14} />
            </button>
          </div>
          {stats.representative_proteins.length === 0 ? (
            <EmptyState title="No protein records" description="No records were returned by the database." />
          ) : (
            <div className="representative-list">
              {stats.representative_proteins.map((protein) => (
                <button
                  className="representative-row"
                  key={protein.protein_id}
                  onClick={() => onOpenProtein(protein.protein_id)}
                  type="button"
                >
                  <span className="protein-avatar"><Dna size={16} /></span>
                  <span className="representative-main">
                    <strong>{protein.protein_name || "Unnamed protein"}</strong>
                    <span>
                      {protein.protein_id}
                      {protein.gene_name ? ` · ${protein.gene_name}` : ""}
                    </span>
                  </span>
                  <span className="representative-length">
                    {protein.length === null ? "—" : `${numberFormat.format(protein.length)} aa`}
                  </span>
                  <ArrowRight className="row-arrow" size={15} />
                </button>
              ))}
            </div>
          )}
        </article>
      </section>

      <div className="data-note">
        <span className="data-note-mark">i</span>
        <span>
          Statistics are queried from the live database. Organism records are not
          available in the current <code>Data</code> schema.
        </span>
      </div>
    </div>
  );
}