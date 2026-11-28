import pandas as pd

aliaseFile = "C:\\Users\\anish\\OneDrive\\Documents\\GitHub\\CSDS341-Final-Project\\Data\\STRING_aliases.txt"
linkFile = "C:\\Users\\anish\\OneDrive\\Documents\\GitHub\\CSDS341-Final-Project\\Data\\STRING_data.txt"
MIN_CONFIDENCE_SCORE = 900

aliases = pd.read_csv(aliaseFile, sep="\t")
aliases = aliases.rename(columns={"#string_protein_id": "string_id"})

is_uniprot = aliases["source"].str.contains("UniProt_AC", na=False)
uniprot_map = aliases.loc[is_uniprot, ["string_id", "alias"]]
uniprot_map = uniprot_map.rename(columns={"alias": "uniprot_id"})

is_ensg = aliases["source"].str.contains("Ensembl_gene", na=False)
ensg_map = aliases.loc[is_ensg, ["string_id", "alias"]]
ensg_map = ensg_map.rename(columns={"alias": "ensembl_gene_id"})

links = pd.read_csv(linkFile, sep=" ")
high_conf_links = links[links["combined_score"] >= MIN_CONFIDENCE_SCORE].copy()

high_conf_links["ensp_1"] = high_conf_links["protein1"].str.split(".", n=1).str[1]
high_conf_links["ensp_2"] = high_conf_links["protein2"].str.split(".", n=1).str[1]

uniprot_map.to_csv("string_to_uniprot.csv", index=False)
ensg_map.to_csv("string_to_ensg.csv", index=False)
high_conf_links.to_csv("highest_conf_interactions.csv", index=False)

