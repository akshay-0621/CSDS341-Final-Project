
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
  ReachableEntitiesResponse,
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
  const url = `${API_ROOT}${path}`;

  let response: Response;

  try {
    response = await fetch(url, {
      method: "GET",
      headers: {
        Accept: "application/json",
      },
    });
  } catch (error) {
    console.error("API connection error:", error);

    throw new ApiError(
      "Cannot connect to the API. Check whether the FastAPI server is running.",
      0,
    );
  }

  const responseText = await response.text();

  let data: unknown = null;

  try {
    data = responseText ? JSON.parse(responseText) : null;
  } catch {
    data = responseText;
  }

  if (!response.ok) {
    console.error("API request failed:", {
      url,
      status: response.status,
      response: data,
    });

    let message = `Request failed (${response.status})`;

    if (typeof data === "string" && data.trim()) {
      message = data;
    } else if (data && typeof data === "object") {
      const errorData = data as {
        detail?: unknown;
        message?: unknown;
        error?: unknown;
      };

      const detail =
        errorData.detail ??
        errorData.message ??
        errorData.error;

      if (typeof detail === "string") {
        message = detail;
      } else if (detail !== undefined) {
        message = JSON.stringify(detail);
      }
    }

    throw new ApiError(message, response.status);
  }

  if (data === null) {
    throw new ApiError(
      `The API returned an empty response for ${path}`,
      response.status,
    );
  }

  return data as T;
}

export const getDashboardStats = () =>
  request<DashboardStats>("/dashboard/stats");

export const searchProteins = (
  filters: ProteinFilters,
  limit: number,
  offset: number,
) =>
  request<PageResponse<ProteinSummary>>(
    withQuery("/proteins/search", {
      ...filters,
      limit,
      offset,
    }),
  );

export const getProtein = (accession: string) =>
  request<ProteinDetailsResponse>(
    `/proteins/${encodeURIComponent(accession)}`
  );

export const getProteinDomains = (accession: string) =>
  request<ProteinDomainResponse>(
    `/proteins/${encodeURIComponent(accession)}/domains`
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
    withQuery("/domains", { q, limit, offset })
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
    )
  );

export const globalSearch = (q: string, limit = 6) =>
  request<GlobalSearchResponse>(
    withQuery("/search", { q, limit })
  );

export interface ReachableEntitiesParams {
  start_id: string;
  start_type: string;
  max_hops: number;
  target_type?: string;
  graph_method: "A" | "B";
  limit: number;
}

export const getReachableEntities = (
  params: ReachableEntitiesParams,
) =>
  request<ReachableEntitiesResponse>(
    withQuery("/graph/reachable", {
      start_id: params.start_id,
      start_type: params.start_type,
      max_hops: params.max_hops,
      target_type: params.target_type,
      graph_method: params.graph_method,
      limit: params.limit,
    }),
  );
