library(biomformat)
library(microbiome)
library(phyloseq)
library(data.table)
library(RColorBrewer)
library(dplyr)
packageVersion('phyloseq')
# library(finriskmetagcommon) # DEPRECATE
library(ggplot2)
library(gridExtra)
library(cowplot)
library(ggpubr)
library(grid)
library(gtable)

library(survival)
library(smoothHR)
library(tibble)
library(magrittr)

library(scales)

library(network)
library(sna)
library(GGally)
library(grid)
library(SpiecEasi)


source("code/main_setup.R")

pltdir <- 'output/figures/figure_subnets_shogun/'
if (!dir.exists(pltdir)) {
  dir.create(pltdir, recursive=TRUE)
}


# for tables
outdir <- ('output/tables/spieceasi_tables/')
if (!dir.exists(outdir)) {
  dir.create(outdir, recursive=TRUE)
}


inch <- 2.54
