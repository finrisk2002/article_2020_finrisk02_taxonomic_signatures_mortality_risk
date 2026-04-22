
# Load phyloseq
pseq <- readRDS(file = genus_level_phyloseq_path)

# Edit genus names for a smoother R experience
pseq <- dirty_genus_names(pseq)

# Add CLR abundances
pseq <- add_clr_abundances_to_meta_data(pseq)



data <- meta(pseq)

# Independent variables
genera <- taxa_names(pseq)

genus_cox <- cox_wrapper(data = data,
                        predictors = genera,
                        covariates = covariates,
                        alpha_level = 1,  
                        status = status,
                        time_to_event = time_to_event,
                        splines = splines,
                        normalize = normalize,
                        test_ph_assumption = test_ph_assumption)



# Edit results
output_table <-  genus_cox[["neat_results"]] %>% 
  mutate(Genus = Predictor) %>%
  select(one_of("Genus", "Coefficient", "Coefficient SE", "HR",
                "P (adjusted)", "Test Statistic Value", "Test Statistic", "Association"))


output_table <- output_table %>% 
  mutate(Predictor = clean_genus_names(Genus)) %>% 
  mutate(Genus = Predictor) %>% 
  select(-Predictor)


## Round P values
output_table$`P (adjusted)` <- round(output_table$`P (adjusted)`, 5)



# Write .xlsx and .csv tables 
write.xlsx(output_table,
           file = paste0(out_tabledir , "cox_genus.xlsx"))

write.table(output_table,
           file = paste0(out_tabledir , "cox_genus.tsv"),
           sep = "\t", 
           row.names = FALSE)










