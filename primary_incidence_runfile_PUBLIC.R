
### Study: COVID-19 Incidence in InCHEHC #
# Aim: Generate estimates of incidence during COVID-19 periods
#Author: D. Pavlyshyn 
#Edited: A. Thomas
#Date started approx 30 April  2026 
#




# Load Packages -----------------------------------------------------------


pacman::p_load(
  tidyverse,
  rstan,
  posterior
)


# Load Data ---------------------------------------------------------------

### LOad data here 

# Adjusted ----------------------------------------------------------------


#Specify covariate design matrix 
#country = cohort country factor, 
#risk group =factor of key population (MSM, HIDU etc.)
design_mat <- model.matrix(
  ~country_fct + as.factor(riskgrp2),
  data = primary_inf_sample
)


#Specify data file 
long_dat <- list(
  N          = nrow(primary_inf_sample),
  event      = primary_inf_sample$event,
  p_cov      = ncol(design_mat), 
  t1         = primary_inf_sample$timetoC1_y,
  t2         = primary_inf_sample$timetoC2_y, 
  a          = primary_inf_sample$timeneg_y,
  b          = primary_inf_sample$timetopos_y,
  covariates = t(design_mat)
)

#Set wd to call STAN file 
setwd("/working_groups/modelling/InCHECH/InCHEHC merge 2/Analyses/SpontaneousClearance_COVID19Incidence/code/git/covid-incidence/model building")

#Run model 
fit <- stan(
  model_name = "primaryinc_alldata_adjusted",
  file = "interval_primary.stan",
  data = long_dat,
  iter = 4000L, 
  chains=4, 
  cores = 4
) 


#Save Data 
save(fit, file = paste0(analysis_path, "/SpontaneousClearance_COVID19Incidence/data/covid/primaryfit_alldata_adjusted.RData")) 






# Interaction  ------------------------------------------------------------


X_main <- model.matrix(
  ~country_fct  + as.factor(riskgrp2),
  data = primary_inf_sample)

#Create a second design matrix for the interaction term that doesnt include Australia . 
X_int <- model.matrix(  ~country_fct  + as.factor(riskgrp2),
                        data = primary_inf_sample)[,-1]

colnames(X_main) #includes intercept
colnames(X_int) #doesnt include intercept (for interaction)

long_dat <- list(
  N          = nrow(primary_inf_sample),
  event      = primary_inf_sample$event,
  p_main     = ncol(X_main), 
  p_int      = ncol(X_int),
  t1         = primary_inf_sample$timetoC1_y,
  t2         = primary_inf_sample$timetoC2_y, 
  a          = primary_inf_sample$timeneg_y,
  b          = primary_inf_sample$timetopos_y,
  X_main     = t(X_main),
  X_int      = t(X_int)
)

fit <- stan(
  model_name = "alldata_primary_sensitivity",
  file = "interval_itx_sensitivity.stan",
  data = long_dat,
  iter = 4000L, 
  chains=4, 
  cores = 4
) 

df_res <- summarise_draws(fit, .cores=4)



