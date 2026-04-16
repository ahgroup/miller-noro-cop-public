################################### HEADER #####################################
### SCRIPT: Model fitting, accounting for censoring with different LoDs      ###
### AUTHOR: Savannah Hammerton                                               ###
### PURPOSE: This script will fit all the models used in the sensitivity     ###
###          analysis with different assigned LoD levels and pull all needed ###
###          results for later plots and  tables. Pulled results will be     ###
###          saved as .rds files in the results/output folder.               ###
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
# Load simple logistic regression stan model
logistic_mod <- 
  cmdstan_model(here::here(
    "code/stan-code/logistic-model-censoring.stan"))

# Load simple gamma poisson stan model
gamma_mod <- 
  cmdstan_model(here::here("code/stan-code/gamma-model-censoring.stan"))

# Load interaction logistic regression stan model
int_logistic_mod <- 
  cmdstan_model(here::here(
    "code/stan-code/int-logistic-model-censoring.stan"
  ))

# Load interaction gamma regression stan model
int_gamma_mod <- 
  cmdstan_model(here::here(
    "code/stan-code/int-gamma-model-censoring.stan"
  ))

## Load functions from `model-functions.R` script-------------------------------
source(here::here("code/model-functions.R"))

add_lod_column <- function(data) {
  if (!"ab" %in% colnames(data)) {
    stop("Column 'ab' not found in dataset.")
  }
  
  data |> 
    dplyr::mutate(
      LoD = dplyr::case_when(
        ab == "giipgm" ~ log(92),
        ab == "giiiga" ~ log(3.1),
        ab == "giiigg" ~ log(1.6),
        ab == "giipan" ~ log(1), #no real lower lod, putting 1 to get 0s
        ab == "nvpgm" ~ log(12.5),
        ab == "nviga" ~ log(3.1),
        ab == "nvigg" ~ log(1.6),
        ab == "nvpan" ~ log(1), #no real lower lod, putting 1 to get 0s
        ab == "prechalpgm" ~ log(12.5),
        ab == "prechaliga" ~ log(0.13),
        ab == "prechaligg" ~ log(1),
        ab == "prechalpan" ~ log(1),
        TRUE ~ NA_real_  # Fallback to prevent empty argument error
      )
    )
}


get_lod_value <- function(antibody) {
  lod_values <- c(
    giipgm = log(92),
    giiiga = log(3.1),
    giiigg = log(1.6),
    giipan = log(1),  # No real lower LoD, putting 1 to get 0s
    nvpgm  = log(12.5),
    nviga  = log(3.1),
    nvigg  = log(1.6),
    nvpan  = log(1),   # No real lower LoD, putting 1 to get 0s
    prechalpgm = log(12.5),
    prechaliga = log(0.13),
    prechaligg = log(1),
    prechalpan = log(1)
  )
  
  if (!antibody %in% names(lod_values)) {
    stop("Invalid antibody name.")
  }
  
  return(lod_values[[antibody]])
}


# Model fitting and result compiling--------------------------------------------
## Simple regression models-----------------------------------------------------
### Bivalent vaccine study------------------------------------------------------
#### GII.4 antibodies-----------------------------------------------------------

##### Logistic regression-------------------------------------------------------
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
          "results/output/mod-res/different-lod/res_gii_logistic_simple.rds"))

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
          "results/output/predictions/different-lod/df_preds_gii_logistic_simple.rds"))

## Compile prior/posterior samples 
samples_gii_logistic_simple <- 
  purrr::map2(gii_logistic_simple, names(gii_logistic_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_gii_logistic_simple,
        here::here("results/output/samples/different-lod/samples_gii_logistic_simple.rds"))



##### Gamma poisson regression--------------------------------------------------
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
          "results/output/mod-res/different-lod/res_gii_gamma_simple.rds"))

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
          "results/output/predictions/different-lod/df_preds_gii_gamma_simple.rds"))

## Compile prior/posterior samples 
samples_gii_gamma_simple <- 
  purrr::map2(gii_gamma_simple, names(gii_gamma_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_gii_gamma_simple,
        here::here("results/output/samples/different-lod/samples_gii_gamma_simple.rds"))



#### GI.1 antibodies------------------------------------------------------------
##### Logistic regression-------------------------------------------------------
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
          "results/output/mod-res/different-lod/res_nv_logistic_simple.rds"))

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
          "results/output/predictions/different-lod/df_preds_nv_logistic_simple.rds"))

## Compile prior/posterior samples 
samples_nv_logistic_simple <- 
  purrr::map2(nv_logistic_simple, names(nv_logistic_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_nv_logistic_simple,
        here::here("results/output/samples/different-lod/samples_nv_logistic_simple.rds"))


##### Gamma poisson regression--------------------------------------------------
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
          "results/output/mod-res/different-lod/res_nv_gamma_simple.rds"))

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
          "results/output/predictions/different-lod/df_preds_nv_gamma_simple.rds"))

## Compile prior/posterior samples 
samples_nv_gamma_simple <- 
  purrr::map2(nv_gamma_simple, names(nv_gamma_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_nv_gamma_simple,
        here::here("results/output/samples/different-lod/samples_nv_gamma_simple.rds"))





#### Monovalent vaccine study----------------------------------------------------
##### Logistic regression-------------------------------------------------------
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
          "results/output/mod-res/different-lod/res_prechal_logistic_simple.rds"))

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
          "results/output/predictions/different-lod/df_preds_prechal_logistic_simple.rds"))

## Compile prior/posterior samples 
samples_prechal_logistic_simple <- 
  purrr::map2(prechal_logistic_simple, names(prechal_logistic_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_prechal_logistic_simple,
        here::here(
          "results/output/samples/different-lod/samples_prechal_logistic_simple.rds"))

##### Gamma poisson regression-------------------------------------------------- 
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
          "results/output/mod-res/different-lod/res_prechal_gamma_simple.rds"))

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
          "results/output/predictions/different-lod/df_preds_prechal_gamma_simple.rds"))

## Compile prior/posterior samples 
samples_prechal_gamma_simple <- 
  purrr::map2(prechal_gamma_simple, names(prechal_gamma_simple),
              prior_post_simple)

### Save samples 
saveRDS(samples_prechal_gamma_simple,
        here::here(
          "results/output/samples/different-lod/samples_prechal_gamma_simple.rds"))


## Interaction regression models----------------------------------------------
### Bivalent vaccine study------------------------------------------------------
#### GII.4 antibodies-----------------------------------------------------------
##### Logistic regression with interaction--------------------------------------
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
          "results/output/mod-res/different-lod/res_gii_logistic_interaction.rds"))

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
          "results/output/predictions/different-lod/df_preds_gii_logistic_interaction.rds"))

## Compile prior/posterior samples 
samples_gii_logistic_interaction <- 
  purrr::map2(gii_logistic_interaction, names(gii_logistic_interaction),
              prior_post_interaction)

### Save samples 
saveRDS(samples_gii_logistic_interaction,
        here::here(
          "results/output/samples/different-lod/samples_gii_logistic_interaction.rds"))


##### Gamma poisson regression with interaction---------------------------------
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
          "results/output/mod-res/different-lod/res_gii_gamma_interaction.rds"))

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
          "results/output/predictions/different-lod/df_preds_gii_gamma_interaction.rds"))

## Compile prior/posterior samples 
samples_gii_gamma_interaction <- 
  purrr::map2(gii_gamma_interaction, names(gii_gamma_interaction),
              prior_post_interaction)

### Save samples 
saveRDS(samples_gii_gamma_interaction,
        here::here(
          "results/output/samples/different-lod/samples_gii_gamma_interaction.rds"))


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
          "results/output/mod-res/different-lod/res_nv_logistic_interaction.rds"))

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
          "results/output/predictions/different-lod/df_preds_nv_logistic_interaction.rds"))

## Compile prior/posterior samples 
samples_nv_logistic_interaction <- 
  purrr::map2(nv_logistic_interaction, names(nv_logistic_interaction),
              prior_post_interaction)
### Save samples 
saveRDS(samples_nv_logistic_interaction,
        here::here(
          "results/output/samples/different-lod/samples_nv_logistic_interaction.rds"))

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
          "results/output/mod-res/different-lod/res_nv_gamma_interaction.rds"))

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
          "results/output/predictions/different-lod/df_preds_nv_gamma_interaction.rds"))

## Compile prior/posterior samples 
samples_nv_gamma_interaction <- 
  purrr::map2(nv_gamma_interaction, names(nv_gamma_interaction),
              prior_post_interaction)
### Save samples 
saveRDS(samples_nv_gamma_interaction,
        here::here(
          "results/output/samples/different-lod/samples_nv_gamma_interaction.rds"))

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
          "results/output/mod-res/different-lod/res_prechal_logistic_interaction.rds"))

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
          "results/output/predictions/different-lod/df_preds_prechal_logistic_interaction.rds"))

## Compile prior/posterior samples 
samples_prechal_logistic_interaction <- 
  purrr::map2(prechal_logistic_interaction, names(prechal_logistic_interaction),
              prior_post_interaction)

### Save samples 
saveRDS(samples_prechal_logistic_interaction,
        here::here(
          "results/output/samples/different-lod/samples_prechal_logistic_interaction.rds"))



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
          "results/output/mod-res/different-lod/res_prechal_gamma_interaction.rds"))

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
          "results/output/predictions/different-lod/df_preds_prechal_gamma_interaction.rds"))

## Compile prior/posterior samples 
samples_prechal_gamma_interaction <- 
  purrr::map2(prechal_gamma_interaction, names(prechal_gamma_interaction),
              prior_post_interaction)

### Save samples 
saveRDS(samples_prechal_gamma_interaction,
        here::here(
          "results/output/samples/different-lod/samples_prechal_gamma_interaction.rds"))
