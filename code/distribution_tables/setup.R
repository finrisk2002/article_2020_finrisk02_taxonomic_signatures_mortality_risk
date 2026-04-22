outdir <- 'output/tables/final/distribution_tables/'
if (!dir.exists(outdir)) {
  dir.create(outdir, recursive=TRUE)
}

source("code/final/main_setup.R")