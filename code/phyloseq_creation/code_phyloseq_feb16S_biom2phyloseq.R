library(biomformat)
library(phyloseq)
library(microbiome)
library(reshape2)
library(dplyr)
library(ape)
library(finriskmetagcommon)
library(data.table)



### sample data
pheno_data <- read_pheno_data2(pheno_file)
# obtain descriptions etc metadata for our covariates
desc.file <- system.file("extdata", "cv_descriptions.csv", package = "finriskmetagcommon", mustWork = TRUE)
names.df <- filter(read_metadata_descriptions(desc.file),
                   Ignored.Covariate.in.Cross.Sectional.Analysis.Aaro20181115 == 0)

# transform categorical variables to factors and other post-processing
pheno_data_clean <- clean_pheno_data(pheno_data, names.df)

### outdir
outdir <- "input/"

### OTUs, taxonomy, phylogenetic tree

otu_counts <-  biomformat::biom_data(biomformat::read_biom(biom_file = biom_file))


taxatsv <- read.table(taxonomy_path, header=TRUE, sep="\t", stringsAsFactors=FALSE)
taxatsv[,"TaxonNoWS"] <- gsub(" ", "", taxatsv[,"Taxon"])


# g__ -> g__unknown etc
taxatsv[,"TaxonCleaned"] <- taxatsv[,"TaxonNoWS"]

for (r in c("k__", "p__", "c__", "o__", "f__", "g__", "s__")) {

  taxatsv[,"TaxonCleaned"] <- sapply(taxatsv[,"TaxonCleaned"], function (x) {
                                 gsub(paste0(r,"(;|$)"), paste0(r,"unknown;"), x)
                   })
}

# give all tags OTU names such as OTU1, etc.

taxatsv[,"OTU"] <- paste0("OTU", 1:nrow(taxatsv))

otu_fnames <- sapply(rownames(otu_counts), function (dnatag) {
                       if (dnatag %in% taxatsv$Feature.ID) {
                         taxatsv[taxatsv$Feature.ID==dnatag,"OTU"]
                       }
                       else {
                         "unidentified"
                       }
                   })

n_nomatch <- sum(otu_fnames == "unidentified")

otu_fnames[otu_fnames == "unidentified"] <- paste0("unidentified", 1:n_nomatch)

rownames(otu_counts) <- otu_fnames
otu <- otu_table(as.matrix(otu_counts), taxa_are_rows=T)

# add unidentified to taxatsv
taxtable <- rbind(taxatsv[,c("OTU", "TaxonCleaned")],
                  data.frame(OTU=paste0("unidentified", 1:n_nomatch), TaxonCleaned=""))

otu_taxtable <- build_tax_table(lapply(taxtable[,"TaxonCleaned"], function (x) parse_taxonomy_qiime(x)))

taxa_names(otu_taxtable) <- taxtable[,"OTU"]

pseq <- phyloseq(otu, pheno_data_clean, otu_taxtable)
saveRDS(pseq, file = file.path(outdir,"phyloseq.rds"))

