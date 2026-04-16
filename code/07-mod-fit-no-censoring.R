################################### HEADER #####################################
### SCRIPT: Model fitting, no censoring                                      ###
### AUTHOR: Savannah Hammerton                                               ###
### PURPOSE: This script will fit all the models used in the main text and   ###
###          supplement, and pull all needed results for later plots and     ###
###          tables. Pulled results with be saved as .rds files in the       ###
###          results/output folder. The models here do not account for       ###
###          for censoring and uses all titers as they were recorded in the  ###
###          initial data sets.                                              ###
################################# END HEADER ###################################

# First steps-------------------------------------------------------------------

## Load packages---------------------------------------------------------------- 
library(here)
library(cmdstanr)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tidybayes)
library(posterior)

## Load data--------------------------------------------------------------------
# Load bivalent vaccine study data
dat_biv <- readRDS(here::here("data/dat_biv.rds")) 

# Load monovalent vaccine study data
dat_mon <- readRDS(here::here("data/dat_mon.rds")) 

## Load stan models-------------------------------------------------------------
# Load logistic regression stan model
logistic_mod <- 
  cmdstan_model(here::here(
    "code/stan-code/logistic-model.stan"
    ))

# Load gamma poisson stan model
gamma_mod <- 
  cmdstan_model(here::here(
    "code/stan-code/gamma-model.stan"
  ))

## Load functions from appropriate model functions script-----------------------
source(here::here("code/model-functions-no-censoring.R"))


# Model fitting and result compiling--------------------------------------------
## Bivalent vaccine study-------------------------------------------------------
### GII.4 antibodies------------------------------------------------------------
#### Simple regression models---------------------------------------------------

##### Simple logistic regression for GII.4 antibodies--------------------------- 
# Fit models
gii_logistic_simple <-
  model_wrap_simple(
    data = dat_biv,
    model = "logistic",
    ab = "gii"
  )

## Pull model results and diagnostics 
res_gii_logistic_simple <- 
  purrr::map2(gii_logistic_simple, names(gii_logistic_simple),
              model_res_simple) 

### Save model results 
saveRDS(res_gii_logistic_simple,
        here::here(
          "results/output/mod-res/no-censoring/res_gii_logistic_simple.rds"))

## Compile predictions 
preds_gii_logistic_simple <-
  purrr::map2(gii_logistic_simple, names(gii_logistic_simple),
              predictions_simple)

### Get predictions ready for plotting
df_preds_gii_logistic_simple <- 
  purrr::map(preds_gii_logistic_simple, pull_preds_simple)

#### Save predictions  
saveRDS(df_preds_gii_logistic_simple,
        here::here(
          "results/output/predictions/no-censoring/df_preds_gii_logistic_simple.rds"))

## Compile prior/posterior samples 
samples_gii_logistic_simple <- 
  purrr::map2(gii_logistic_simple, names(gii_logistic_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_gii_logistic_simple,
        here::here("results/output/samples/no-censoring/samples_gii_logistic_simple.rds"))



##### Simple gamma poisson regression for GII.4 antibodies----------------------
# Fit models
gii_gamma_simple <- 
  model_wrap_simple(
    data = dat_biv,
    model = "gamma",
    ab = "gii"
  )

## Pull model results and diagnostics 
res_gii_gamma_simple <- 
  purrr::map2(gii_gamma_simple, names(gii_gamma_simple),
              model_res_simple) 

### Save model results 
saveRDS(res_gii_gamma_simple,
        here::here(
          "results/output/mod-res/no-censoring/res_gii_gamma_simple.rds"))

## Compile predictions 
preds_gii_gamma_simple <-
  purrr::map2(gii_gamma_simple, names(gii_gamma_simple),
              predictions_simple)

### Get predictions ready for plotting 
df_preds_gii_gamma_simple <- 
  purrr::map(preds_gii_gamma_simple, pull_preds_simple)

#### Save predictions 
saveRDS(df_preds_gii_gamma_simple,
        here::here(
          "results/output/predictions/no-censoring/df_preds_gii_gamma_simple.rds"))

## Compile prior/posterior samples 
samples_gii_gamma_simple <- 
  purrr::map2(gii_gamma_simple, names(gii_gamma_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_gii_gamma_simple,
        here::here("results/output/samples/no-censoring/samples_gii_gamma_simple.rds"))

#### Interaction regression models----------------------------------------------

##### Interaction logistic regression models for GII.4 antibodies---------------
# Fit models
gii_logistic_interaction <- 
  model_wrap_interaction(
    data = dat_biv,
    model = "logistic",
    ab = "gii"
  )

## Pull model results and diagnostics 
res_gii_logistic_interaction <- 
  purrr::map2(gii_logistic_interaction, names(gii_logistic_interaction),
              model_res_interaction) 

### Save model results 
saveRDS(res_gii_logistic_interaction,
        here::here(
          "results/output/mod-res/no-censoring/res_gii_logistic_interaction.rds"))

## Compile predictions 
preds_gii_logistic_interaction <-
  purrr::map2(gii_logistic_interaction, names(gii_logistic_interaction),
              predictions_interaction)

### Get predictions ready for plotting 
df_preds_gii_logistic_interaction <-
  purrr::map(preds_gii_logistic_interaction, pull_preds_interaction)

#### Save predictions 
saveRDS(df_preds_gii_logistic_interaction,
        here::here(
          "results/output/predictions/no-censoring/df_preds_gii_logistic_interaction.rds"))

 ## Compile prior/posterior samples 
samples_gii_logistic_interaction <- 
  purrr::map2(gii_logistic_interaction, names(gii_logistic_interaction),
              prior_post_interaction)

### Save samples 
saveRDS(samples_gii_logistic_interaction,
        here::here(
          "results/output/samples/no-censoring/samples_gii_logistic_interaction.rds"))


##### Interaction gamma poisson regression for GII.4 antibodies-----------------
# Fit models
gii_gamma_interaction <- 
  model_wrap_interaction(
    data = dat_biv,
    model = "gamma",
    ab = "gii"
  )

## Pull model results and diagnostics 
res_gii_gamma_interaction <- 
  purrr::map2(gii_gamma_interaction, names(gii_gamma_interaction),
              model_res_interaction) 

### Save model results 
saveRDS(res_gii_gamma_interaction,
        here::here(
          "results/output/mod-res/no-censoring/res_gii_gamma_interaction.rds"))

## Compile predictions 
preds_gii_gamma_interaction <-
  purrr::map2(gii_gamma_interaction, names(gii_gamma_interaction),
              predictions_interaction)

### Get predictions ready for plotting 
df_preds_gii_gamma_interaction <-
  purrr::map(preds_gii_gamma_interaction, pull_preds_interaction)

#### Save predictions 
saveRDS(df_preds_gii_gamma_interaction,
        here::here(
          "results/output/predictions/no-censoring/df_preds_gii_gamma_interaction.rds"))

## Compile prior/posterior samples 
samples_gii_gamma_interaction <- 
  purrr::map2(gii_gamma_interaction, names(gii_gamma_interaction),
              prior_post_interaction)

### Save samples 
saveRDS(samples_gii_gamma_interaction,
        here::here(
          "results/output/samples/no-censoring/samples_gii_gamma_interaction.rds"))

### GI.1 antibodies-------------------------------------------------------------
#### Simple regression models---------------------------------------------------

##### Simple logistic regression for GI.1 antibodies----------------------------
# Fit models
nv_logistic_simple <- 
  model_wrap_simple(
    data = dat_biv,
    model = "logistic",
    ab = "nv"
  )

## Pull model results and diagnostics 
res_nv_logistic_simple <- 
  purrr::map2(nv_logistic_simple, names(nv_logistic_simple),
              model_res_simple) 

### Save model results 
saveRDS(res_nv_logistic_simple,
        here::here(
          "results/output/mod-res/no-censoring/res_nv_logistic_simple.rds"))

## Compile predictions 
preds_nv_logistic_simple <-
  purrr::map2(nv_logistic_simple, names(nv_logistic_simple),
              predictions_simple)

### Get predictions ready for plotting
df_preds_nv_logistic_simple <- 
  purrr::map(preds_nv_logistic_simple, pull_preds_simple)

#### Save predictions  
saveRDS(df_preds_nv_logistic_simple,
        here::here(
          "results/output/predictions/no-censoring/df_preds_nv_logistic_simple.rds"))

## Compile prior/posterior samples 
samples_nv_logistic_simple <- 
  purrr::map2(nv_logistic_simple, names(nv_logistic_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_nv_logistic_simple,
        here::here("results/output/samples/no-censoring/samples_nv_logistic_simple.rds"))


##### Simple gamma poisson regression for GI.1 antibodies-----------------------
# Fit models
nv_gamma_simple <- 
  model_wrap_simple(
    data = dat_biv,
    model = "gamma",
    ab = "nv"
  )

## Pull model results and diagnostics 
res_nv_gamma_simple <- 
  purrr::map2(nv_gamma_simple, names(nv_gamma_simple),
              model_res_simple) 

### Save model results 
saveRDS(res_nv_gamma_simple,
        here::here(
          "results/output/mod-res/no-censoring/res_nv_gamma_simple.rds"))

## Compile predictions 
preds_nv_gamma_simple <-
  purrr::map2(nv_gamma_simple, names(nv_gamma_simple),
              predictions_simple)

### Get predictions ready for plotting
df_preds_nv_gamma_simple <- 
  purrr::map(preds_nv_gamma_simple, pull_preds_simple)

#### Save predictions  
saveRDS(df_preds_nv_gamma_simple,
        here::here(
          "results/output/predictions/no-censoring/df_preds_nv_gamma_simple.rds"))

## Compile prior/posterior samples 
samples_nv_gamma_simple <- 
  purrr::map2(nv_gamma_simple, names(nv_gamma_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_nv_gamma_simple,
        here::here("results/output/samples/no-censoring/samples_nv_gamma_simple.rds"))
 


#### Interaction regression models----------------------------------------------
##### Interaction logistic regression for GI.1 antibodies-----------------------
# Fit models
nv_logistic_interaction <- 
  model_wrap_interaction(
    data = dat_biv,
    model = "logistic",
    ab = "nv"
  )

## Pull model results and diagnostics 
res_nv_logistic_interaction <- 
  purrr::map2(nv_logistic_interaction, names(nv_logistic_interaction),
              model_res_interaction) 

### Save model results 
saveRDS(res_nv_logistic_interaction,
        here::here(
          "results/output/mod-res/no-censoring/res_nv_logistic_interaction.rds"))

## Compile predictions 
preds_nv_logistic_interaction <-
  purrr::map2(nv_logistic_interaction, names(nv_logistic_interaction),
              predictions_interaction)

### Get predictions ready for plotting
df_preds_nv_logistic_interaction <- 
  purrr::map(preds_nv_logistic_interaction, pull_preds_interaction)

#### Save predictions  
saveRDS(df_preds_nv_logistic_interaction,
        here::here(
          "results/output/predictions/no-censoring/df_preds_nv_logistic_interaction.rds"))

## Compile prior/posterior samples 
samples_nv_logistic_interaction <- 
  purrr::map2(nv_logistic_interaction, names(nv_logistic_interaction),
              prior_post_interaction)
### Save samples 
saveRDS(samples_nv_logistic_interaction,
        here::here(
          "results/output/samples/no-censoring/samples_nv_logistic_interaction.rds"))

##### Interaction gamma poisson regression for GI.1 antibodies------------------
# Fit models
nv_gamma_interaction <- 
  model_wrap_interaction(
    data = dat_biv,
    model = "gamma",
    ab = "nv"
  )

## Pull model results and diagnostics 
res_nv_gamma_interaction <- 
  purrr::map2(nv_gamma_interaction, names(nv_gamma_interaction),
              model_res_interaction) 

### Save model results 
saveRDS(res_nv_gamma_interaction,
        here::here(
          "results/output/mod-res/no-censoring/res_nv_gamma_interaction.rds"))

## Compile predictions 
preds_nv_gamma_interaction <-
  purrr::map2(nv_gamma_interaction, names(nv_gamma_interaction),
              predictions_interaction)

### Get predictions ready for plotting
df_preds_nv_gamma_interaction <- 
  purrr::map(preds_nv_gamma_interaction, pull_preds_interaction)

#### Save predictions  
saveRDS(df_preds_nv_gamma_interaction,
        here::here(
          "results/output/predictions/no-censoring/df_preds_nv_gamma_interaction.rds"))

## Compile prior/posterior samples 
samples_nv_gamma_interaction <- 
  purrr::map2(nv_gamma_interaction, names(nv_gamma_interaction),
              prior_post_interaction)
### Save samples 
saveRDS(samples_nv_gamma_interaction,
        here::here(
          "results/output/samples/no-censoring/samples_nv_gamma_interaction.rds"))

## Monovalent vaccine study-----------------------------------------------------
#### Simple regression models---------------------------------------------------

##### Simple logistic regression for GI.1 antibodies----------------------------
# Fit models
prechal_logistic_simple <- 
  model_wrap_simple(
    data = dat_mon,
    model = "logistic",
    ab = "prechal"
  )

## Pull model results and diagnostics 
res_prechal_logistic_simple <- 
  purrr::map2(prechal_logistic_simple, names(prechal_logistic_simple),
              model_res_simple) 

### Save model diagnostics 
saveRDS(res_prechal_logistic_simple,
        here::here(
          "results/output/mod-res/no-censoring/res_prechal_logistic_simple.rds"))

## Compile predictions 
preds_prechal_logistic_simple <-
  purrr::map2(prechal_logistic_simple, names(prechal_logistic_simple),
              predictions_simple)

### Get predictions ready for plotting
df_preds_prechal_logistic_simple <- 
  purrr::map(preds_prechal_logistic_simple, pull_preds_simple)

#### Save predictions results 
saveRDS(df_preds_prechal_logistic_simple,
        here::here(
          "results/output/predictions/no-censoring/df_preds_prechal_logistic_simple.rds"))

## Compile prior/posterior samples 
samples_prechal_logistic_simple <- 
  purrr::map2(prechal_logistic_simple, names(prechal_logistic_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_prechal_logistic_simple,
        here::here(
          "results/output/samples/no-censoring/samples_prechal_logistic_simple.rds"))

##### Simple gamma poisson regression for GI.1 antibodies----------------------- 
# Fit models
prechal_gamma_simple <- 
  model_wrap_simple(
    data = dat_mon,
    model = "gamma",
    ab = "prechal"
  )

## Pull model results and diagnostics 
res_prechal_gamma_simple <- 
  purrr::map2(prechal_gamma_simple, names(prechal_gamma_simple),
              model_res_simple) 

### Save model diagnostics 
saveRDS(res_prechal_gamma_simple,
        here::here(
          "results/output/mod-res/no-censoring/res_prechal_gamma_simple.rds"))

## Compile predictions 
preds_prechal_gamma_simple <-
  purrr::map2(prechal_gamma_simple, names(prechal_gamma_simple),
              predictions_simple)

### Get predictions ready for plotting
df_preds_prechal_gamma_simple <- 
  purrr::map(preds_prechal_gamma_simple, pull_preds_simple)

#### Save predictions results 
saveRDS(df_preds_prechal_gamma_simple,
        here::here(
          "results/output/predictions/no-censoring/df_preds_prechal_gamma_simple.rds"))

## Compile prior/posterior samples 
samples_prechal_gamma_simple <- 
  purrr::map2(prechal_gamma_simple, names(prechal_gamma_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_prechal_gamma_simple,
        here::here(
          "results/output/samples/no-censoring/samples_prechal_gamma_simple.rds"))


#### Interaction regression models----------------------------------------------
##### Interaction logistic regression for GI.1 antibodies-----------------------
# Fit models
prechal_logistic_interaction <- 
  model_wrap_interaction(
    data = dat_mon,
    model = "logistic",
    ab = "prechal"
  )

## Pull model results and diagnostics 
res_prechal_logistic_interaction <- 
  purrr::map2(prechal_logistic_interaction, names(prechal_logistic_interaction),
              model_res_interaction) 

### Save model diagnostics 
saveRDS(res_prechal_logistic_interaction,
        here::here(
          "results/output/mod-res/no-censoring/res_prechal_logistic_interaction.rds"))

## Compile predictions 
preds_prechal_logistic_interaction <-
  purrr::map2(prechal_logistic_interaction, names(prechal_logistic_interaction),
              predictions_interaction)

### Get predictions ready for plotting
df_preds_prechal_logistic_interaction <- 
  purrr::map(preds_prechal_logistic_interaction, pull_preds_interaction)

#### Save predictions results 
saveRDS(df_preds_prechal_logistic_interaction,
        here::here(
          "results/output/predictions/no-censoring/df_preds_prechal_logistic_interaction.rds"))

## Compile prior/posterior samples 
samples_prechal_logistic_interaction <- 
  purrr::map2(prechal_logistic_interaction, names(prechal_logistic_interaction),
              prior_post_interaction)

### Save samples 
saveRDS(samples_prechal_logistic_interaction,
        here::here(
          "results/output/samples/no-censoring/samples_prechal_logistic_interaction.rds"))



##### Interaction gamma poisson regression for GI.1 antibodies------------------ 
# Fit models
prechal_gamma_interaction <- 
  model_wrap_interaction(
    data = dat_mon,
    model = "gamma",
    ab = "prechal"
  )

## Pull model results and diagnostics 
res_prechal_gamma_interaction <- 
  purrr::map2(prechal_gamma_interaction, names(prechal_gamma_interaction),
              model_res_interaction) 

### Save model diagnostics 
saveRDS(res_prechal_gamma_interaction,
        here::here(
          "results/output/mod-res/no-censoring/res_prechal_gamma_interaction.rds"))

## Compile predictions 
preds_prechal_gamma_interaction <-
  purrr::map2(prechal_gamma_interaction, names(prechal_gamma_interaction),
              predictions_interaction)

### Get predictions ready for plotting
df_preds_prechal_gamma_interaction <- 
  purrr::map(preds_prechal_gamma_interaction, pull_preds_interaction)

#### Save predictions results 
saveRDS(df_preds_prechal_gamma_interaction,
        here::here(
          "results/output/predictions/no-censoring/df_preds_prechal_gamma_interaction.rds"))

## Compile prior/posterior samples 
samples_prechal_gamma_interaction <- 
  purrr::map2(prechal_gamma_interaction, names(prechal_gamma_interaction),
              prior_post_interaction)

### Save samples 
saveRDS(samples_prechal_gamma_interaction,
        here::here(
          "results/output/samples/no-censoring/samples_prechal_gamma_interaction.rds"))
