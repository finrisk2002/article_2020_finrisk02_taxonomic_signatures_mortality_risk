library(biomformat)
library(microbiome)
library(vegan)


pltdir <- 'output/figures/figure_ordination/'
if (!dir.exists(pltdir)) {
  dir.create(pltdir, recursive=TRUE)
}


# Compute Bray-Curtis dissimilarity matrix, on species level taxonomic

phfs.pseq <- readRDS(species_level_phyloseq_path)


phfs.rel <- microbiome::transform(phfs.pseq, 'compositional')
otu <- abundances(phfs.rel)
bray.dist.m <- vegdist(t(otu), method="bray")

saveRDS(bray.dist.m, file = "output/raw_output/phf_species_d50k_bray_dist_m.rds")