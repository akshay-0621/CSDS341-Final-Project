import pandas as pd
def protein_gene_cleaner():
    file = "data\\uniprot_csv\\Protein_Ensembl.csv"

    protein_ensembl = pd.read_csv(file, sep=",")
    protein_ensemble_subset = protein_ensembl[["protein_id", "ensembl_gene_id"]].copy()
    protein_ensemble_subset["ensembl_gene_id"] = protein_ensemble_subset["ensembl_gene_id"].str.split(".", n=1).str[0]
    protein_ensemble_subset = protein_ensemble_subset.drop_duplicates(subset=["protein_id", "ensembl_gene_id"])

    protein_ensemble_subset.to_csv("data\\uniprot_csv\\Protein_Gene_For_DB.csv", index=False)

def interaction_cleaner():
    file = "data\\STRING_csv\\uniprot_highest_conf_interactions.csv"
    interactions = pd.read_csv(file, sep=",")
    interactions_subset = interactions[["protein1", "protein2", "combined_score"]].copy()
    interactions_subset = interactions_subset.drop_duplicates(subset=["protein1", "protein2"])
    interactions_subset.to_csv("data\\STRING_csv\\Interaction_For_DB.csv", index=False)

#Domain CSV is already in correct format

def protein_domain_cleaner():
    file = "data\\uniprot_csv\\Protein_InterPro.csv"
    protein_domain = pd.read_csv(file, sep=",")
    protein_domain_subset = protein_domain[["protein_id", "interpro_id"]].copy().rename(columns={"interpro_id":"domain_id"})
    protein_domain_subset.to_csv("data\\uniprot_csv\\Protein_Domain_For_DB.csv", index=False)

def protein_cleaner():
    file = "data\\uniprot_csv\\Protein.csv"
    protein = pd.read_csv(file, sep=",")
    protein_subset = protein[["protein_id", "entry_name", "protein_name","protein_existence"]].copy()
    protein_seq = pd.read_csv("data\\uniprot_csv\\Protein_Sequence.csv", sep = ",")
    protein_final = pd.merge(protein_subset, protein_seq, on="protein_id", how = "inner", validate = "one_to_one")

    primary_gene = pd.read_csv("data\\uniprot_csv\\Protein_Gene.csv", sep = ",")
    is_primary_gene = primary_gene["name_type"] == "primary"
    gene_map = primary_gene.loc[is_primary_gene, ["protein_id", "gene_name"]]
    gene_map = gene_map.drop_duplicates(subset=["protein_id"], keep="first")
    gene_map["gene_name"] = gene_map["gene_name"].str.split(" ").str[0]
    protein_final = pd.merge(protein_final, gene_map, on = "protein_id", how = "left", validate = "one_to_one")
    protein_final.to_csv("data\\FINAL\\Protein_For_DB.csv", index=False)


protein_cleaner()