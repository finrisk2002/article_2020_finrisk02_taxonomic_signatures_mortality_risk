
pseq <- readRDS(genus_level_phyloseq_path)

spieceasi_th001 <- readRDS(paste0(datadir,
                                  "/spieceasi_core_genus_glasso_nl30_th001.RDs"))

p <- main_subnet_analysis_figures(pseq, datadir, pltdir, spieceasi_th001)


pdf(paste0(pltdir, "snfig_core_abundance_subnet4.pdf"), width = 18/2.54, height = 6/2.54)
p$pall_allsns
dev.off()