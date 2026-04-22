# Cox regression: cause of death ~ Enterobacteriaceae

## Settings ****************** ####



# Load phyloseq
pseq <- readRDS(file = genus_level_phyloseq_path)

# Edit genus names for a smoother R experience
pseq <- dirty_genus_names(pseq)

# Causes of death
pseq <- get_causes_of_death(pseq)


# CLR transform and add to pseq
aggregate_taxa_clr_transform <- function(pseq,
                                         level = "Family") {
  
  
  tax_df <- tax_table(pseq) %>%
    as.data.frame() %>% 
    rownames_to_column()
  
  fams <- unique(tax_df  %>% pull(Family)) %>% 
    as.character
  
  
  aggregates <- lapply(fams, function(f) {
    
    genera <- tax_df %>% 
      filter(Family == f) %>% 
      pull(rowname) %>% 
      as.character()
    
    aggregated <- t(abundances(pseq))[, genera] %>% 
      as.data.frame %>% 
      rowSums()
    
    return(aggregated)
  }) %>%
    do.call(cbind, .)
  
  fams[is.na(fams)] <- "Other"
  colnames(aggregates) <- fams
  
  
  # CLR
  aggregated_clr <- aggregates %>% 
    t %>% 
    microbiome::transform("compositional") %>% 
    microbiome::transform("clr") %>% 
    t
  
  
  return(aggregated_clr)
  
}

sample_data(pseq) <- cbind(meta(pseq), aggregate_taxa_clr_transform(pseq, "Family"))


data <- meta(pseq)


causes <- as.character(unique(data$cause_of_death))
causes <- causes[!is.na(causes)]

# Cause specific Cox regression
cause_cox <- lapply(c("All", causes), function(x) {
  
  mydata <- data %>% 
    mutate(CAUSE_DEATH = ifelse(cause_of_death != x,
                                0, 1)) %>% 
    mutate(CAUSE_DEATH = ifelse(DEATH == 0, 0, CAUSE_DEATH))
  
  # Use differential status for causes
  my_status <- ifelse(x == "All", "DEATH", "CAUSE_DEATH")
  
  cox <- cox_wrapper_with_covariates(data = mydata,
                                     predictors = "Enterobacteriaceae",
                                     covariates = covariates,
                                     alpha_level = 1, ## here alpha = 1 to get non-significant results in neat format
                                     status = my_status,
                                     time_to_event = time_to_event,
                                     splines = splines,
                                     normalize = normalize)
  
  cox <- lapply(cox, function(df) {
    
    df %>% 
      mutate(Cause_Of_Death = x)
    
  })
  
  
  return(cox)
})


# Combine tables
cause_cox <- lapply(names(cause_cox[[1]]), function(tbl) {
  
  lapply(cause_cox, function(X) X[[tbl]]) %>% 
    do.call(rbind, .)
  
}) %>%
  set_names(names(cause_cox[[1]]))


## Tables ******************** ####

# Get linear results in sweet format
output_table <- cause_cox$neat_results %>% 
  filter(Association == "linear", 
         Variable == "Enterobacteriaceae") %>% 
  mutate(FDR = p.adjust(P, "BH")) %>% 
  select(1:HR, FDR, everything(), -c(P))


# Write table
write.xlsx(output_table %>% 
             mutate(FDR = round(FDR, 5)),
           file = "output/tables/cause_of_death_enterobacteriaceae_continuous.xlsx", 
           colWidths = "auto")


## Write tsv table
write.table(output_table %>% 
              mutate(FDR = round(FDR, 5)),
            file = "output/tables/cause_of_death_enterobacteriaceae_continuous.tsv",
            sep = "\t", 
            row.names = FALSE)


## Forest plot *************** ####

## Forest Plot
plot_df <- cause_cox$results %>%
  filter(linearity == "linear", 
         variable == "Enterobacteriaceae") %>% 
  mutate(FDR = p.adjust(p, "BH"), 
         HR = paste0(round(exp(coef), 2), 
                     " (", round(exp(coef - 1.96*se_coef), 2), 
                     "-", round(exp(coef + 1.96*se_coef), 2), ")")) %>% 
  select(HR, FDR, Cause_Of_Death) %>% 
  mutate(HR_full = HR %>% 
           gsub("95% CI, ", "", .), 
         HR = gsub("95% CI, ", "", HR)) %>%
  separate(HR,
           into = c("HR", "CI"),
           sep = " ") %>% 
  separate(CI, 
           into = c("lower", "upper"), 
           sep = "-") %>%
  mutate(lower = gsub("\\(", "", lower) %>%
           as.numeric, 
         upper = gsub("\\)", "", upper) %>%
           as.numeric, 
         HR = HR %>% 
           as.numeric) %>% 
  mutate(n = ifelse(Cause_Of_Death == "Cancer", c(table(data$cause_of_death))["Cancer"],
                    ifelse(Cause_Of_Death == "Cardiovascular", c(table(data$cause_of_death))["Cardiovascular"],
                           ifelse(Cause_Of_Death == "Gastrointestinal", c(table(data$cause_of_death))["Gastrointestinal"],
                                  ifelse(Cause_Of_Death == "Neurological", c(table(data$cause_of_death))["Neurological"],
                                         ifelse(Cause_Of_Death == "Respiratory", c(table(data$cause_of_death))["Respiratory"],
                                                ifelse(Cause_Of_Death == "Other", c(table(data$cause_of_death))["Other"],
                                                       sum(table(data$cause_of_death))))))))) %>% 
  arrange(desc(HR))




numbers_df <- plot_df %>%  
  select(mean = HR, lower, upper) %>%
  rbind(rep(NA, 3), .)


text_df <- plot_df %>% 
  select(Cause_Of_Death, n, HR_full, FDR) %>% 
  mutate(FDR = round(FDR, 3))


## Manually add zeroes and use exponential notation to decimals for better visuals
text_df[text_df$Cause_Of_Death == "Gastrointestinal", "HR_full"] <- text_df[text_df$Cause_Of_Death == "Gastrointestinal", "HR_full"] %>%
  gsub("8 ", "80 ", .)

text_df[text_df$Cause_Of_Death == "Neurological", "HR_full"] <- text_df[text_df$Cause_Of_Death == "Neurological", "HR_full"] %>%
  gsub("9-", "90-", .)

text_df[text_df$Cause_Of_Death == "Other", "HR_full"] <- text_df[text_df$Cause_Of_Death == "Other", "HR_full"] %>%
  gsub("1.1", "1.10", .)


table_text <- list(
  # c(text_df$Cause_Of_Death),
  # c(text_df$n), 
  c("Cause of Death", text_df$Cause_Of_Death), 
  c("Deaths", text_df$n),
  c("HR", text_df$HR_full),
  c("FDR",
    append(append(list(expression("2.2x10"^-4)),
                  sprintf("%.3f", text_df$FDR[2:3])), 
           append(list(expression("9.5x10"^-5)),
                  sprintf("%.3f", text_df$FDR[5:7])))
  )
)





# 2 column version

pdf(file = "output/figures/figure_survival/cause_of_death_enterobacteriaceae_wide.pdf",
    width = 18/2.54,
    height = 1.75)
forestplot(table_text, 
           numbers_df,
           new_page = TRUE,
           is.summary = c(TRUE, rep(FALSE,7)),
           align = "l",
           graph.pos = "right",
           graphwidth = unit(50, "mm"),
           colgap = unit(7.5, "mm"),
           # boxsize = unit("5", "mm"),
           mar = unit(rep(5.5, times = 4),
                      "points"), 
           lwd.ci = unit(0.75, "mm"), 
           lwd.xaxis = unit(0.75, "mm"),  
           xlab = "Hazard Ratio",
           xticks = c(.75, 1, 2, 3),
           x.ticks.digits = 0,
           xlog = TRUE,
           txt_gp = fpTxtGp(ticks  = gpar(fontsize = 11), 
                            xlab  = gpar(fontsize = 11),
                            label = gpar(fontsize = 7)),
           col = fpColors(box = "black",
                          line = "black",
                          summary = "royalblue"))
dev.off()


# 1 column version

pdf(file = "output/figures/figure_survival/cause_of_death_enterobacteriaceae_narrow.pdf",
    width = 8.8/2.54,
    height = 1.5)
forestplot(table_text, 
           numbers_df,
           new_page = TRUE,
           is.summary = c(TRUE, rep(FALSE,7)),
           align = "l",
           graph.pos = "right",
           graphwidth = unit(25, "mm"),
           colgap = unit(2.5, "mm"),
           # boxsize = unit("5", "mm"),
           mar = unit(rep(5.5, times = 4),
                      "points"), 
           lwd.ci = unit(0.5, "mm"), 
           lwd.xaxis = unit(0.75, "mm"),  
           xlab = "Hazard Ratio",
           xticks = c(.75, 1, 2, 3),
           x.ticks.digits = 0,
           xlog = TRUE,
           txt_gp = fpTxtGp(ticks  = gpar(fontsize = 9), 
                            xlab  = gpar(fontsize = 9),
                            label = gpar(fontsize = 5)),
           col = fpColors(box = "black",
                          line = "black",
                          summary = "royalblue"))
dev.off()

