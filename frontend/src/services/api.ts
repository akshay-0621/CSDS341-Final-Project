import type {
  DashboardStats,
  Domain,
  DomainProteinsResponse,
  GlobalSearchResponse,
  PageResponse,
  ProteinDetailsResponse,
  ProteinSummary,
  ProteinRelationshipsResponse,
  ProteinDomainResponse,
} from "../types";

const API_ROOT = "/api";

export interface ProteinFilters {
  accession?: string;
  gene?: string;
  name?: string;
  organism?: string;
}

export interface ApiHealth {
  status: "connected";
  database: string;
}

export class ApiError extends Error {
  constructor(
    message: string,
    readonly status: number,
  ) {
    super(message);
    this.name = "ApiError";
  }
}

export const getHealth = () => request<ApiHealth>("/health");

function withQuery(
  path: string,
  values: Record<string, string | number | undefined>,
): string {
  const params = new URLSearchParams();
  for (const [key, value] of Object.entries(values)) {
    if (value !== undefined && String(value).trim() !== "") {
      params.set(key, String(value));
    }
  }
  const query = params.toString();
  return query ? `${path}?${query}` : path;
}

async function request<T>(path: string): Promise<T> {
  let response: Response;
  try {
    response = await fetch(`${API_ROOT}${path}`);
  } catch {
    throw new ApiError(
      "The API could not be reached. Confirm that the FastAPI server is running.",
      0,
    );
  }

  if (!response.ok) {
    let message = `Request failed (${response.status})`;
    try {
      const body = (await response.json()) as { detail?: string };
      if (body.detail) message = body.detail;
    } catch {
      // Use the HTTP status message when the server does not return JSON.
    }
    throw new ApiError(message, response.status);
  }
  return (await response.json()) as T;
}

export const getDashboardStats = () =>
  request<DashboardStats>("/dashboard/stats");

export const searchProteins = (
  filters: ProteinFilters,
  limit: number,
  offset: number,
) =>
  request<PageResponse<ProteinSummary>>(
    withQuery("/proteins/search", { ...filters, limit, offset }),
  );

export const getProtein = (accession: string) =>
  request<ProteinDetailsResponse>(`/proteins/${encodeURIComponent(accession)}`);

export const getProteinDomains = (accession: string) =>
  request<ProteinDomainResponse>(
    `/proteins/${encodeURIComponent(accession)}/domains`,
  );

export const getProteinInteractions = (
  accession: string,
  limit = 25,
  offset = 0,
) =>
  request<ProteinRelationshipsResponse>(
    withQuery(
      `/proteins/${encodeURIComponent(accession)}/interactions`,
      { limit, offset },
    ),
  );

export const searchDomains = (
  q: string,
  limit: number,
  offset: number,
) =>
  request<PageResponse<Domain>>(
    withQuery("/domains", { q, limit, offset }),
  );

export const getDomainProteins = (
  interproId: string,
  limit = 25,
  offset = 0,
) =>
  request<DomainProteinsResponse>(
    withQuery(
      `/domains/${encodeURIComponent(interproId)}/proteins`,
      { limit, offset },
    ),
  );

export const globalSearch = (q: string, limit = 6) =>
  request<GlobalSearchResponse>(withQuery("/search", { q, limit }));
