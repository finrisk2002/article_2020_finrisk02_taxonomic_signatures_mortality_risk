
# Load functions
source("code/R_functions.R")

# set up output directory 
source("code/survival_analysis/set_up.R")

# survival analysis settings (covariates, alpha level etc.)
source("code/survival_analysis/cox_settings.R")


## Cox regression scripts *****************************

# Diversity (PCA 1-3, Shannon, Observed)
source("code/survival_analysis/PCA_cox.R")

# Individual genera
source("code/survival_analysis/genus_cox.R")

# Subnets
source("code/survival_analysis/subnet_cox.R")

# Functional groups
source("code/survival_analysis/functional_cox.R")


## Survival Random Forest *****************************

# Random survival forest for core genera, covariates and core + covariates
source("code/survival_analysis/survival_random_forest.R")

# Cross validation for random forest p-values
source("code/survival_analysis/survival_random_forest_cross_validation.R")


## Figures ********************************************

if (!exists("create_figures") || create_figures == TRUE) {
  
  ## Main figures ***********
  
  # Fig. 2: mortality ~ PCs
  source("code/survival_analysis/create_figure_pca_mortality_association.R")
  
  # Fig. 3: cause of death ~ Enterobacteriaceae
  source("code/survival_analysis/create_figure_cause_of_death_enterobacteriaceae_continuous.R")
  
  
  ## Supp. figures ***********
  
  # Supp. Fig. 2: PC3 in eastern/western Finland
  source("code/survival_analysis/create_figure_PC3_east_west_mortality.R")
  
  # Supp. Fig. 3: PC 1-3 driver species
  source("code/survival_analysis/create_figure_PC_drivers.R")
  
  # Supp. Fig. 4: PC 3 drivers in EAST/WEST
  source("code/survival_analysis/create_figure_PC3_drivers_east_west.R")
  
  # Supp. Fig. 5: cause of death ~ PC3
  source("code/survival_analysis/create_figure_PC3_HR_cause_of_death_continuous.R")
  
  # Supp. Fig. 6: Individual genera and core importance
  source("code/survival_analysis/create_figure_genus_panel_srf_importance.R")
  
}