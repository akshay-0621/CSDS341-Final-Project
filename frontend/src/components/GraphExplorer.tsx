
import { useState, type FormEvent } from "react";
import { Network, Search, LoaderCircle } from "lucide-react";
import {
  getReachableEntities,
  type ReachableEntitiesParams,
} from "../services/api";
import type { ReachableEntitiesResponse } from "../types";

const entityTypes = [
  { value: "protein", label: "Protein" },
  { value: "gene", label: "Gene" },
  { value: "domain", label: "Domain" },
  { value: "go_term", label: "GO term" },
  { value: "disease", label: "Disease" },
];

export default function GraphExplorer() {
  const [startId, setStartId] = useState("");
  const [startType, setStartType] = useState("protein");
  const [maxHops, setMaxHops] = useState(2);
  const [resultLimit, setResultLimit] = useState(10);
  const [targetType, setTargetType] = useState("");
  const [graphMethod, setGraphMethod] = useState<"A" | "B">("A");

  const [data, setData] = useState<ReachableEntitiesResponse | null>(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState("");

  async function handleSearch(event: FormEvent<HTMLFormElement>) {
    event.preventDefault();

    if (!startId.trim()) {
      setError("Enter an entity ID to start the search.");
      return;
    }

    setLoading(true);
    setError("");
    setData(null);

    const params: ReachableEntitiesParams = {
      start_id: startId.trim(),
      start_type: startType,
      max_hops: maxHops,
      target_type: targetType || undefined,
      graph_method: graphMethod,
    };

    try {
      const response = await getReachableEntities(params);
      setData(response);
    } catch (err) {
      setError(
        err instanceof Error
          ? err.message
          : "Something went wrong while searching the graph.",
      );
    } finally {
      setLoading(false);
    }
  }

  return (
    <div className="graph-explorer">
      <section className="graph-intro">
        <div className="graph-intro-icon">
          <Network size={25} />
        </div>
        <div>
          <h2>Explore entity relationships</h2>
          <p>
            Find entities connected to a protein, gene, domain, GO term, or
            disease using graph traversal.
          </p>
        </div>
      </section>

      <section className="graph-search-card">
        <div className="graph-section-heading">
          <h2>Graph search</h2>
          <p>Choose a starting entity and traversal settings.</p>
        </div>

        <form onSubmit={handleSearch} className="graph-form">
          <div className="graph-form-grid">
            <label className="graph-field">
              Starting entity ID
              <input
                type="text"
                value={startId}
                onChange={(event) => setStartId(event.target.value)}
                placeholder="e.g. P04637"
                required
              />
            </label>

            <label className="graph-field">
              Starting entity type
              <select
                value={startType}
                onChange={(event) => setStartType(event.target.value)}
              >
                {entityTypes.map((type) => (
                  <option key={type.value} value={type.value}>
                    {type.label}
                  </option>
                ))}
              </select>
            </label>

            <label className="graph-field">
              Maximum hops
              <select
                value={maxHops}
                onChange={(event) => setMaxHops(Number(event.target.value))}
              >
                {[1, 2, 3, 4, 5].map((number) => (
                  <option key={number} value={number}>
                    {number} {number === 1 ? "hop" : "hops"}
                  </option>
                ))}
              </select>
            </label>

            <label className="graph-field">
              Target entity type
              <select
                value={targetType}
                onChange={(event) => setTargetType(event.target.value)}
              >
                <option value="">All entity types</option>
                {entityTypes.map((type) => (
                  <option key={type.value} value={type.value}>
                    {type.label}
                  </option>
                ))}
              </select>
            </label>
            <label className="graph-field">
  Results limit
  <select
    value={resultLimit}
    onChange={(event) => setResultLimit(Number(event.target.value))}
  >
    {[5, 10, 20, 50].map((number) => (
      <option key={number} value={number}>
        {number} results
      </option>
    ))}
  </select>
</label>
          </div>

          <div className="graph-form-bottom">
            <div className="graph-method">
              <span>Graph method</span>
              <label>
                <input
                  type="radio"
                  name="graphMethod"
                  value="A"
                  checked={graphMethod === "A"}
                  onChange={() => setGraphMethod("A")}
                />
                Method A
              </label>
              <label>
                <input
                  type="radio"
                  name="graphMethod"
                  value="B"
                  checked={graphMethod === "B"}
                  onChange={() => setGraphMethod("B")}
                />
                Method B
              </label>
            </div>

            <button className="graph-search-button" type="submit" disabled={loading}>
              {loading ? (
                <>
                  <LoaderCircle size={17} className="graph-spinner" />
                  Searching...
                </>
              ) : (
                <>
                  <Search size={17} />
                  Explore relationships
                </>
              )}
            </button>
          </div>
        </form>
      </section>

      {error && (
        <div className="graph-error" role="alert">
          {error}
        </div>
      )}

      {data && (
        <section className="graph-results">
          <div className="graph-results-heading">
            <div>
              <h2>Search results</h2>
              <p>
                Starting from {data.start_type}: {data.start_id}
              </p>
            </div>
            <div className="graph-result-count">
              <strong>{data.count}</strong>
              <span>Entities found</span>
            </div>
          </div>

          <div className="graph-result-summary">
            <span>Maximum hops: {data.max_hops}</span>
            <span>Method: {data.graph_method}</span>
            <span>Target: {data.target_type || "All types"}</span>
          </div>

          {data.results.length === 0 ? (
            <p className="graph-empty">
              No reachable entities were found for these settings.
            </p>
          ) : (
            <div className="graph-table-wrapper">
              <table className="graph-table">
                <thead>
                  <tr>
                    <th>Entity type</th>
                    <th>Entity ID</th>
                    <th>Hops</th>
                    <th>Relationship path</th>
                  </tr>
                </thead>
                <tbody>
                  {data.results.map((entity, index) => (
                    <tr key={`${entity.entity_type}-${entity.entity_id}-${index}`}>
                      <td>
                        <span className="graph-type-tag">
                          {entity.entity_type}
                        </span>
                      </td>
                      <td className="graph-entity-id">{entity.entity_id}</td>
                      <td>{entity.hops}</td>
                      <td className="graph-path">
  {Array.isArray(entity.path)
    ? entity.path.map((step, index) => {
        if (typeof step === "object" && step !== null) {
          const relationship = step as {
            source_id?: string;
            target_id?: string;
            relationship_type?: string;
          };

          return (
            <div key={index} className="graph-relationship">
              <strong>{relationship.source_id}</strong>
              <span> → </span>
              <strong>{relationship.target_id}</strong>
              <small className="graph-relationship-type">
  {relationship.relationship_type?.replaceAll("_", " ")}
</small>
            </div>
          );
        }
        return <div key={index}>{String(step)}</div>;
      })
    : "—"}
</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
        </section>
      )}
    </div>
  );
}
