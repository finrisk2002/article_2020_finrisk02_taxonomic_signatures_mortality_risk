library(microbiome)
library(vegan)

source("code/create_figure1_map_and_pcoa/setup.R")

# Load the FINRISK data set
datadir <- "input/data_work/"
pcoa_path <- "output/raw_output/phf_species_d50k_bray_pseq_pcoa.rds"

# SHOGUN

phfinrisk_genus <- readRDS(genus_level_phyloseq_path)
phfinrisk_species <- readRDS(species_level_phyloseq_path)
phfs.rel.ord.pcoa <- readRDS(pcoa_path)



