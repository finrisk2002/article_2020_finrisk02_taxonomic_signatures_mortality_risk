
# Load phyloseq
pseq <- readRDS(file = genus_level_phyloseq_path)

# Add CLR abundances
pseq <- dirty_genus_names(pseq)
pseq <- add_clr_abundances_to_meta_data(pseq)
sample_data(pseq) <- cbind(meta(pseq),
                           subnet_abundances(pseq,
                                             subnet_components,
                                             clr = TRUE))


subnet_abundances_clr <- meta(pseq)[, grep("subnet", colnames(meta(pseq)), value = TRUE)]

# Independent variables
subnet_predictors <- paste0("subnet_", 1:4)

# Data for the Cox wrapper
subnet_data <- subnet_abundances_clr %>% 
  as.data.frame() %>% 
  cbind(meta(pseq)[, c(covariates, "DEATH", "DEATH_AGEDIFF")])


# Cox regression
subnet_cox <- cox_wrapper(data = subnet_data,
                          predictors = subnet_predictors,
                          covariates = covariates,
                          alpha_level = 1, ## FDR set to 1 to get all results to neat table
                          status = status,
                          time_to_event = time_to_event,
                          splines = splines,
                          normalize = normalize,
                          test_ph_assumption = FALSE)



# Round p-values
output_table <- subnet_cox$neat_results %>% 
  mutate(`P (adjusted)` = round(`P (adjusted)`, 5))



# Write .xlsx and .csv tables 
write.xlsx(output_table,
           file = paste0(out_tabledir, "cox_subnet.xlsx"), 
           colWidths = "auto")

write.table(output_table,
            file = paste0(out_tabledir, "cox_subnet.tsv"),
            sep = "\t", 
            row.names = FALSE)





