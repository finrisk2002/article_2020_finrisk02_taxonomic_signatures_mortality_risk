# source main_setup for paths
source("code/main_setup.R")

pltdir <- paste0('output/figures/figure_survival/')
if (!dir.exists(pltdir)) {
  dir.create(pltdir, recursive=TRUE)
}

out_tabledir <- paste0('output/tables/survival_tables')
if (!dir.exists(out_tabledir)) {
  dir.create(out_tabledir, recursive=TRUE)
}


## Packages

survival_analysis_packages <- c("microbiome", "survival", "tidyverse", "magrittr", "RColorBrewer", 
                                "knitr", "smoothHR", "reshape2", "cowplot", "ggsci", "openxlsx", 
                                "randomForestSRC", "survivalROC", "ggsignif", "cowplot", 
                                "ggfortify", "grid", "gridExtra", "forestplot")

# Install missing packages
missing_packages <- survival_analysis_packages[!(survival_analysis_packages %in% installed.packages()[,"Package"])]
if(length(missing_packages) != 0) install.packages(missing_packages)

# Load packages
for(p in survival_analysis_packages) library(p, character.only = TRUE)