
source("code/network_analysis/network_functions.R")

is.installed(c("biomformat",
               "microbiome",
               "phyloseq",
               "data.table",
               "RColorBrewer",
               "dplyr",
               "reshape2",
               "SpiecEasi"))



pseq <- readRDS(genus_level_phyloseq_path)

pseq_rel <- core(microbiome::transform(pseq, "compositional"),
						   detection=0.1/100, prevalence=1/100)

pseq_rel_core <- prune_taxa(taxa_names(pseq_rel), pseq)

spieceasi_th001 <- pseq_spieceasi(pseq_rel_core,
                                  lambda.min.ratio=1e-2,
                                  nlambda=30,
                                  rep.num=50,
                                  seed=42,
                                  thresh=0.01)

# stability threshold 0.01 used
saveRDS(spieceasi_th001, paste0(datadir,"/spieceasi_core_genus_glasso_nl30_th001.RDs"))


# east west replication at th001

pseq_rel_core.east <- prune_samples(sample_names(pseq_rel_core)[meta(pseq_rel_core)[,"EAST"] == "EAST"],
                                                 pseq_rel_core)
pseq_rel_core.west <- prune_samples(sample_names(pseq_rel_core)[meta(pseq_rel_core)[,"EAST"] == "WEST"],
                                                 pseq_rel_core)


spieceasi_th001_east <- pseq_spieceasi(pseq_rel_core.east, lambda.min.ratio=1e-2, nlambda=30,
							  	  rep.num=50, seed=42, thresh=0.01)
saveRDS(spieceasi_th001_east,
	paste0(datadir,"/spieceasi_core_genus_glasso_nl30_th001_east.RDs"))


spieceasi_th001_west <- pseq_spieceasi(pseq_rel_core.west, lambda.min.ratio=1e-2, nlambda=30,
							  	  rep.num=50, seed=42, thresh=0.01)
saveRDS(spieceasi_th001_west,
	paste0(datadir,"/spieceasi_core_genus_glasso_nl30_th001_west.RDs"))