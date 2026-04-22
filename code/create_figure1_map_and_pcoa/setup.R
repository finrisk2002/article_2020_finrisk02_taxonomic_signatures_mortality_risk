

pltdir <- paste0('output/figures/figure1_map_stats_pcoa/')
if (!dir.exists(pltdir)) {
  dir.create(pltdir, recursive=TRUE)
}

source("code/main_setup.R")
