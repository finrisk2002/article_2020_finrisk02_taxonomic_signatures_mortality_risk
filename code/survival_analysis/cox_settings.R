
# controlled covariates
covariates <- c("BL_AGE","BMI", "MEN",
                "CURR_SMOKE", "PREVAL_DIAB", "BL_USE_RX_L", 
                "SYSTM", "BP_TREAT")


alpha_level <- 0.05                  # FDR level
normalize <- TRUE                    # Normalize variables before Cox regression
splines <- TRUE                      # Use splines in addition to linear model
status <- "DEATH"                    # Outcome variables
time_to_event <- "DEATH_AGEDIFF"     # Follow-up time
test_ph_assumption <- FALSE


# set seed
seed <- 11235


# Figure dimension settings
font_size <- 7
inch <- 2.54