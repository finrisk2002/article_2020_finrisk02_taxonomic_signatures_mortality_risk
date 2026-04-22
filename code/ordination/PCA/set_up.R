library(dplyr)
library(phyloseq)
library(microbiome)

pltdir <- paste0('output/figures/ordination/')
if (!dir.exists(pltdir)) {
  dir.create(pltdir, recursive=TRUE)
}

source("code/main_setup.R")