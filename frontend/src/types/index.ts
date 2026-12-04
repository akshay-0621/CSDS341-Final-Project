export type Page = "dashboard" | "proteins" | "domains" | "search" | "graph";

export interface ProteinSummary {
  protein_id: string;
  entry_name: string | null;
  protein_name: string | null;
  protein_existence: number | null;
  length: number | null;
  molecular_weight: number | null;
  crc64: string | null;
  primary_gene_id: string | null;
  gene_name: string | null;
  function: string | null;
  organism: string | null;
  subcellular_location: string | null;
}

export interface Gene {
  ensembl_gene_id: string;
  gene_name: string | null;
  description: string | null;
  gene_type: string | null;
  chromosome: string | null;
}

export interface Domain {
  domain_id: string;
  domain_name: string | null;
  short_name: string | null;
  domain_type: string | null;
  description: string | null;
  protein_count: number | null;
}

export interface GoTerm {
  go_id: string;
  go_name: string | null;
  go_category: string | null;
}

export interface DiseaseAssociation {
  disease_id: string;
  disease_name: string | null;
  description: string | null;
  association_score: number | null;
  evidence_count: number | null;
  ensembl_gene_id: string;
  gene_name: string | null;
}

export interface ProteinDetailsResponse {
  protein: Omit<ProteinSummary, "function" | "organism" | "subcellular_location"> & {
    sequence: string | null;
  };
  genes: Gene[];
  domains: Domain[];
  go_terms: GoTerm[];
  diseases: DiseaseAssociation[];
  capabilities: {
    sequence: boolean;
    organism: boolean;
    subcellular_location: boolean;
  };
}

export interface ProteinInteraction {
  protein_id: string;
  entry_name: string | null;
  protein_name: string | null;
  related_accession: string;
  combined_score: number;
}

export interface ProteinRelationshipsResponse {
  total_records: number;
  limit: number;
  offset: number;
  records_returned: number;
  data: ProteinInteraction[];
}

export interface ProteinDomainResponse {
  data: Domain[];
  total_records: number;
}

export interface PageResponse<T> {
  total_records: number;
  limit: number;
  offset: number;
  records_returned: number;
  data: T[];
}

export interface DomainProteinMember {
  protein_id: string;
  entry_name: string | null;
  protein_name: string | null;
  length: number | null;
  primary_gene_id: string | null;
  gene_name: string | null;
}

export interface DomainProteinsResponse extends PageResponse<DomainProteinMember> {
  domain: Domain;
}

export interface RepresentativeProtein {
  protein_id: string;
  entry_name: string | null;
  protein_name: string | null;
  length: number | null;
  gene_name: string | null;
}

export interface DatasetCount {
  name: string;
  records: number;
}

export interface DashboardStats {
  total_proteins: number;
  total_domains: number;
  interacting_proteins: number;
  representative_proteins: RepresentativeProtein[];
  datasets: DatasetCount[];
  capabilities: {
    organism: boolean;
    subcellular_location: boolean;
  };
}

export interface GlobalSearchResponse {
  query: string;
  proteins: Array<Pick<ProteinSummary, "protein_id" | "entry_name" | "protein_name">>;
  domains: Array<Pick<Domain, "domain_id" | "domain_name" | "short_name">>;
  genes: Array<Pick<Gene, "ensembl_gene_id" | "gene_name" | "description">>;
  diseases: Array<{ disease_id: string; disease_name: string | null; description: string | null }>;
  go_terms: GoTerm[];
}

export interface ReachableEntity {
  entity_type: string;
  entity_id: string;
  hops: number;
  path: unknown;
}

export interface ReachableEntitiesResponse {
  start_id: string;
  start_type: string;
  max_hops: number;
  target_type: string | null;
  graph_method: "A" | "B";
  count: number;
  results: ReachableEntity[];
}
