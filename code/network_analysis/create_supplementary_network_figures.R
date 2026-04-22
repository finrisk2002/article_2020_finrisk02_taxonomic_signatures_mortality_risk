pseq <- readRDS(genus_level_phyloseq_path)

## Supplementary Fig 7. abundances and structure of the most robust subnets. 

spieceasi_th001 <- readRDS(paste0(datadir,
                                  "/spieceasi_core_genus_glasso_nl30_th001.RDs"))


p <- full_subnet_analysis_figures(pseq, datadir, pltdir, spieceasi_th001, savefigs=FALSE, pseq_cox_res = pseq_cox_res)

pdf(paste0(pltdir, "snfig_abundance_subnets.pdf"), width = 18/2.54, height = 6/2.54)
p
dev.off()


## Supplementary Fig 8. EAST/WEST subnet comparison

spieceasi_th001.east <- readRDS(paste0(datadir,
                                       "/spieceasi_core_genus_glasso_nl30_th001_east.RDs"))
spieceasi_th001.west <- readRDS(paste0(datadir,
                                       "/spieceasi_core_genus_glasso_nl30_th001_west.RDs"))


spiec.res.east <- spieceasi_th001.east
spiec.res.west <- spieceasi_th001.west


q <- east_west_subnet_analysis_figure(pseq, datadir, pltdir,
                                      spiec.res.east = spiec.res.east,
                                      spiec.res.west = spiec.res.west,
                                      pseq_cox_res = pseq_cox_res)

pdf(paste0(pltdir, "snfig_abundance_subnets.pdf"), width = 18/2.54, height = 6/2.54)
q
dev.off()


