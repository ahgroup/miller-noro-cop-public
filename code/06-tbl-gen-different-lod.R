################################### HEADER #####################################
### SCRIPT: Table generation, different LoD                                  ###
### AUTHOR: Savannah Hammerton                                               ###
### PURPOSE: This script will generate all supplementary tables related to   ###
###          sensitivity analyses with altered limit of detection values     ###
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
library(gtsummary)
library(flextable)
library(officer)

## Load data--------------------------------------------------------------------
# Load bivalent vaccine study data
biv_dat <- readRDS(here::here("data/dat_biv.rds")) 

# Load monovalent vaccine study data
mon_dat <- readRDS(here::here("data/dat_mon.rds")) 

std_border <- officer::fp_border(color = "grey")
out_border <- officer::fp_border(color = "black")

source(here::here("code/model-functions.R"))

### Results and diagnostics data------------------------------------------------
# Load all results and diagnostics data frames created in mod-fit.R script 
res <- list.files(here::here("results/output/mod-res/different-lod"),
                  pattern = "\\.rds$")

res_list <- list()
for (i in 1:length(res)) {
  res_list[[i]] <- readr::read_rds(here::here("results",
                                              "output",
                                              "mod-res",
                                              "different-lod",
                                              res[[i]]))
}

names(res_list) <- stringr::str_remove(res, ".rds")

# GI.1 interaction models (monovalent study)
prechal_interaction_res_unordered <- 
  c(res_list$res_prechal_logistic_interaction,
    res_list$res_prechal_gamma_interaction)
# Reorder the list to ensure the plot grid shows up correctly
prechal_interaction_res <-
  list(prechal_interaction_res_unordered[c(
    1,3,5,7,2,4,6,8,9,10,11,12
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GII.4 interaction models (bivalent study)
gii_interaction_res_unordered <- 
  c(res_list$res_gii_logistic_interaction,
    res_list$res_gii_gamma_interaction)
# Reorder the list to ensure the plot grid shows up correctly
gii_interaction_res <-
  list(gii_interaction_res_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GI.1 interaction models (bivalent study)
nv_interaction_res_unordered <- 
  c(res_list$res_nv_logistic_interaction,
    res_list$res_nv_gamma_interaction)
# Reorder the list to ensure the plot grid shows up correctly
nv_interaction_res <-
  list(nv_interaction_res_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GI.1 simple models (monovalent study)
prechal_simple_res_unordered <- 
  c(res_list$res_prechal_logistic_simple,
    res_list$res_prechal_gamma_simple)
# Reorder the list to ensure the plot grid shows up correctly
prechal_simple_res <-
  list(prechal_simple_res_unordered[c(
    1,3,5,7,2,4,6,8,9,10,11,12
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GII.4 simple models (bivalent study)
gii_simple_res_unordered <- 
  c(res_list$res_gii_logistic_simple,
    res_list$res_gii_gamma_simple)
# Reorder the list to ensure the plot grid shows up correctly
gii_simple_res <-
  list(gii_simple_res_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GI.1 simple models (bivalent study)
nv_simple_res_unordered <- 
  c(res_list$res_nv_logistic_simple,
    res_list$res_nv_gamma_simple)
# Reorder the list to ensure the plot grid shows up correctly
nv_simple_res <-
  list(nv_simple_res_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()


# Pull out coefficients from each model and create data frame 

# GI.1 interaction models (monovalent study)
prechal_interaction_coef <-
  purrr::map(prechal_interaction_res, 1) |> 
  purrr::list_rbind()

# GII.4 interaction models (bivalent study)
gii_interaction_coef <-
  purrr::map(gii_interaction_res, 1) |> 
  purrr::list_rbind()

# GI.1 interaction models (bivalent study)
nv_interaction_coef <-
  purrr::map(nv_interaction_res, 1) |> 
  purrr::list_rbind()

# Create one data frame for all interaction models 
coefs_interaction <- 
  rbind(prechal_interaction_coef,
        gii_interaction_coef,
        nv_interaction_coef)

# Save data frame for referencing in manuscript 
saveRDS(coefs_interaction, 
        here::here("results/output/mod-res/different-lod/coefs_interaction.rds"))

# GI.1 simple models (monovalent study)
prechal_simple_coef <-
  purrr::map(prechal_simple_res, 1) |> 
  purrr::list_rbind()

# GII.4 simple models (bivalent study)
gii_simple_coef <-
  purrr::map(gii_simple_res, 1) |> 
  purrr::list_rbind()

# GI.1 simple models (bivalent study)
nv_simple_coef <-
  purrr::map(nv_simple_res, 1) |> 
  purrr::list_rbind()

# Create one data frame for all simple models 
coefs_simple <- 
  rbind(prechal_simple_coef,
        gii_simple_coef,
        nv_simple_coef)

# Save data frame for referencing in manuscript 
saveRDS(coefs_simple, 
        here::here("results/output/mod-res/different-lod/coefs_simple.rds"))

# Pull out ORs for vaccine group from each interaction model and create 
# data frame
 
prep_or <- function(list, name) {
  dat <- 
    as.data.frame(list[3]) |> 
    dplyr::mutate(Model = name)
  return(dat)
  
}

# GI.1 interaction models (monovalent study)
prechal_interaction_or <-
  purrr::map2(prechal_interaction_res, names(prechal_interaction_res),
              prep_or) |> 
  purrr::list_rbind()

# GII.4 interaction models (bivalent study)
gii_interaction_or <-
  purrr::map2(gii_interaction_res, names(gii_interaction_res),
              prep_or) |> 
  purrr::list_rbind()

# GI.1 interaction models (bivalent study)
nv_interaction_or <-
  purrr::map2(nv_interaction_res, names(nv_interaction_res),
              prep_or) |> 
  purrr::list_rbind()

## Final dataset with all models 
interaction_ors <- 
  rbind(prechal_interaction_or, gii_interaction_or, nv_interaction_or)

## Save dataset 
saveRDS(interaction_ors,
        here::here("results/output/mod-res/different-lod/int_ors.rds")
)

# Pull out diagnostics from each model and create data frame 

# GI.1 interaction models (monovalent study)
prechal_interaction_diag <-
  purrr::map(prechal_interaction_res, 2) |> 
  purrr::list_rbind()

# GII.4 interaction models (bivalent study)
gii_interaction_diag <-
  purrr::map(gii_interaction_res, 2) |> 
  purrr::list_rbind()

# GI.1 interaction models (bivalent study)
nv_interaction_diag <-
  purrr::map(nv_interaction_res, 2) |> 
  purrr::list_rbind()

# Create one data frame for all interaction models 
diags_interaction <- 
  rbind(prechal_interaction_diag,
        gii_interaction_diag,
        nv_interaction_diag)

# Save data frame for referencing in manuscript 
saveRDS(diags_interaction, 
        here::here("results/output/mod-res/diags_interaction.rds"))

# GI.1 simple models (monovalent study)
prechal_simple_diag <-
  purrr::map(prechal_simple_res, 2) |> 
  purrr::list_rbind()

# GII.4 simple models (bivalent study)
gii_simple_diag <-
  purrr::map(gii_simple_res, 2) |> 
  purrr::list_rbind()

# GI.1 simple models (bivalent study)
nv_simple_diag <-
  purrr::map(nv_simple_res, 2) |> 
  purrr::list_rbind()

# Create one data frame for all simple models 
diags_simple <- 
  rbind(prechal_simple_diag,
        gii_simple_diag,
        nv_simple_diag)

# Save data frame for referencing in manuscript 
saveRDS(diags_simple, 
        here::here("results/output/mod-res/diags_simple.rds"))




# Coefficients table------------------------------------------------------------

coefs_simple_tab <- 
  coefs_simple |> 
  dplyr::relocate(Model, .before = everything()) |> 
  janitor::clean_names(case = "title") |> 
  flextable::flextable()

coefs_simple_tab

saveRDS(coefs_simple_tab, 
        here::here("results/tables/different-lod/coefs_simple.Rds"))

coefs_interaction_tab <- 
  coefs_interaction |> 
  dplyr::relocate(Model, .before = everything()) |> 
  janitor::clean_names(case = "title") |> 
  flextable::flextable()

coefs_interaction_tab

saveRDS(coefs_interaction_tab,
        here::here("results/tables/different-lod/coefs_interaction.Rds"))


# Diagnostics table-------------------------------------------------------------


diags_simple_tab <- 
  diags_simple |> 
  dplyr::relocate(Model, .before = everything()) |> 
  janitor::clean_names(case = "title") |> 
  dplyr::rename("N\nDivergent" = `N Divergent`,
                "Max\nTree\nDepth" = `Max Tree Depth`,
                "Min\neBFMI" = `Min e Bfmi`,
                "Min\nESS\n(Tail)" = `Min Ess Tail`,
                "Min\nESS\n(Bulk)" = `Min Ess Bulk`,
                "Max\nRHat" = `Max r Hat`) |> 
  flextable::flextable() |> 
  flextable::border_inner_v(border = std_border) 
  

diags_simple_tab

saveRDS(diags_simple_tab,
        here::here("results/tables/different-lod/diags_simple.Rds"))

diags_interaction_tab <- 
  diags_interaction |> 
  dplyr::relocate(Model, .before = everything()) |> 
  janitor::clean_names(case = "title") |> 
  dplyr::rename("N\nDivergent" = `N Divergent`,
                "Max\nTree\nDepth" = `Max Tree Depth`,
                "Min\neBFMI" = `Min e Bfmi`,
                "Min\nESS\n(Tail)" = `Min Ess Tail`,
                "Min\nESS\n(Bulk)" = `Min Ess Bulk`,
                "Max\nRHat" = `Max r Hat`) |> 
  flextable::flextable()|> 
  flextable::border_inner_v(border = std_border)

diags_interaction_tab

saveRDS(diags_interaction_tab,
        here::here("results/tables/different-lod/diags_interaction.Rds"))
