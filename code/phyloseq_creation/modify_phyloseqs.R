# Add Healthy Food Score
hfc <- read.csv("/csc/fr_metagenome/nutrition/hfc_score_barcode.csv")

hfc_adder <- function(pseq, hfc) {
  rownames(hfc) <- hfc[["Barcode"]]
  
  pheno <- sample_data(pseq)
  
  hfc_df <- data.frame("HFC_score"=hfc[rownames(pheno), "HFC_score"])
  pheno2 <- cbind(pheno, hfc_df)
  pheno2 <- sample_data(pheno2)
  
  sample_data(pseq) <- pheno2
  
  pseq
  
}

pseq_genus_noplasmid <- hfc_adder(pseq, hfc)


# Remove <50k reads
sample_data(pseq) <- cbind(meta(pseq), read_count = colSums(abundances(pseq)))

pseq <- subset_samples(pseq, read_count >= 5e4)


# Aggregate to levels used in analyses

species_pseq <- microbiome::aggregate_taxa(pseq, "Species")
genus_pseq <- microbiome::aggregate_taxa(pseq, "Genus")
phylum_pseq <- microbiome::aggregate_taxa(pseq, "Phylum")

# Remove plasmids
phylum_plasmids <- grepl("Plasmid", taxa_names(pseq_phylum))
genus_plasmids <- grepl("Plasmid", taxa_names(pseq_genus))
species_plasmids <- grepl("Plasmid", taxa_names(pseq_species))

pseq_phylum_noplasmid <- prune_taxa(!phylum_plasmids, pseq_phylum)
pseq_genus_noplasmid <- prune_taxa(!genus_plasmids, pseq_genus)
pseq_species_noplasmid <- prune_taxa(!species_plasmids, pseq_species)


# Save
saveRDS(species_pseq, file = "input/species_phyloseq.rds")
saveRDS(genus_pseq, file = "input/genus_phyloseq.rds")
saveRDS(phylum_pseq, file = "input/phylum_phyloseq.rds")