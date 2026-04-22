# Cox regression for PCA 1-3, Shannon diversity and Observed richness


# Load phyloseq
pseq <- readRDS(file = genus_level_phyloseq_path)
species_pseq <- readRDS(species_level_phyloseq_path)

# Add PCA components and diversity measures 
pseq <- add_pca_components_to_meta_data(pseq, species_pseq, n_axes = 3)
pseq <- add_diversities_to_meta_data(pseq, species_pseq)



data <- meta(pseq)

# Independent variables
diversity_metrics <- c("PC1", "PC2", "PC3", "Shannon", "Observed")

# Cox regression
misc_cox <- cox_wrapper(data = data,
                        predictors = diversity_metrics,
                        covariates = covariates,
                        alpha_level = 1,   # FDR = 1 so the neat table contains non-significant results as requested
                        status = status,
                        time_to_event = time_to_event,
                        splines = splines,
                        normalize = normalize,
                        test_ph_assumption = test_ph_assumption)



output_table <- misc_cox$neat_results %>% 
  filter(Association == "linear")


# Write .xlsx and .csv tables 
write.xlsx(output_table,
           file = paste0(out_tabledir , "/cox_PCA_diversity.xlsx"), 
           colWidths = "auto")

write.table(output_table,
            file = paste0(out_tabledir , "/cox_PCA_diversity.tsv"),
            sep = "\t", 
            row.names = FALSE)

