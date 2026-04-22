
datadir <- paste0("output/raw_output/")

## Paths

# Raw data files
pheno_file <- "input/phenotype.RData"
biom_file <- "input/otu_file.biom"
taxonomy_path <- "input/16S_taxonomy.tsv"
functional_activities_path <- "input/functional_activity.rds"
ko_metabolite_terms_path <- "input/ko_metabolite_terms.txt"

# Additional data for map in Fig. 1. 
municipality_path <- "input/numerot3.xlsx"
fin_shape_path <- "input/kuntajako_2017_maa_alueet.shp"

# For downstream analyses
species_level_phyloseq_path <- "input/species_phyloseq.rds"
genus_level_phyloseq_path <- "input/genus_phyloseq.rds"
phylum_level_phyloseq_path <- "input/phylum_phyloseq.rds"


  
if (!dir.exists(datadir)) {
  dir.create(datadir, recursive=TRUE)
}


create_figures <- TRUE # set FALSE if env does not support X11.


