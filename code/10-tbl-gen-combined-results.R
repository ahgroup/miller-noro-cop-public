################################### HEADER #####################################
### SCRIPT: Table generation, account for censoring [main analysis]          ###
### AUTHOR: Savannah Miller                                                  ###
### PURPOSE: This script will produce all tables used in the main text and   ### 
###          supplement associated with the main analysis.                   ###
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

# Define what each variable should be renamed as 
rename_rules <-
  c(
    "infect_protect" = "InfProt",
    "vord_protect" = "VorDProt",
    "pdi_protect" = "PDIProt",
    "vesikari" = "MVS",
    "prechalpan" = "GI.1(IN-Mon) Pan-Ig",
    "prechaligg" = "GI.1(IN-Mon) IgG",
    "prechaliga" = "GI.1(IN-Mon) IgA",
    "prechalpgm" = "GI.1(IN-Mon) HBGA",
    "giipan" = "GII.4(IM-Biv) Pan-Ig",
    "giiiga" = "GII.4(IM-Biv) IgA",
    "giiigg" = "GII.4(IM-Biv) IgG",
    "giipgm" = "GII.4(IM-Biv) HBGA",
    "nvpan" = "GI.1(IM-Biv) Pan-Ig",
    "nviga" = "GI.1(IM-Biv) IgA",
    "nvigg" = "GI.1(IM-Biv) IgG",
    "nvpgm" = "GI.1(IM-Biv) HBGA"    
  )

rename_variable <- function(data, column) {
  data |> 
    dplyr::mutate({{ column }} := dplyr::recode({{ column }}, !!!rename_rules))
}



# Combined results tables-------------------------------------------------------
# Here, I will pull in results datasets from the sensitivity analyses so I can
# create tables that compare results from the different models (but the same
# antibody/outcome combinations)
# 

## Simple regression coefficients-----------------------------------------------
coefs_simple_nocens <- 
  readRDS(here::here(
    "results/output/mod-res/no-censoring/coefs_simple.Rds"
  )) |> 
  dplyr::mutate(Method = "No Censoring",
                mean = round(exp(as.numeric(mean)), digits = 2),
                q5 = round(exp(as.numeric(q5)), digits = 2),
                q95 = round(exp(as.numeric(q95)), digits = 2))

coefs_simple_differentlod <- 
  readRDS(here::here(
    "results/output/mod-res/different-lod/coefs_simple.rds"
  )) |> 
  dplyr::mutate(Method = "Different Lod",
                mean = round(exp(as.numeric(mean)), digits = 2),
                q5 = round(exp(as.numeric(q5)), digits = 2),
                q95 = round(exp(as.numeric(q95)), digits = 2))

coefs_simple_cens <- 
  readRDS(here::here(
    "results/output/mod-res/coefs_simple.rds"
  )) |> 
  dplyr::mutate(Method = "Censoring [Main]",
                mean = round(exp(as.numeric(mean)), digits = 2),
                q5 = round(exp(as.numeric(q5)), digits = 2),
                q95 = round(exp(as.numeric(q95)), digits = 2))

coefs_simple_main <-
  coefs_simple_cens |> 
  dplyr::mutate(variable = ifelse(
    variable == "alpha", "alpha", "beta"
  )) |> 
  tidyr::separate(Model, 
                  into = c("Antibody", "Outcome"), sep = "_", 
                  extra = "merge") |> 
  dplyr::select(Antibody, Outcome, 
                "Variable" = variable, "Mean" = mean, q5, q95) |> 
  dplyr::arrange(Antibody, 
                 Outcome) |>
  rename_variable(Antibody) |> 
  rename_variable(Outcome) 

coefs_table_main <-
  flextable::flextable(coefs_simple_main) |> 
  flextable::set_caption("Exponentiated coeffeficients of all main censoring univariable analysis models")

saveRDS(coefs_table_main,
        here::here("results/tables/coefs_table_main.rds")) 

coefs_simple_sens <- 
  rbind(coefs_simple_nocens, coefs_simple_differentlod)

coefs_ready_simple_sens <- 
  coefs_simple_sens |> 
  dplyr::mutate(variable = ifelse(
    variable == "alpha", "alpha", "beta"
  )) |> 
  tidyr::separate(Model, 
                  into = c("Antibody", "Outcome"), sep = "_", 
                  extra = "merge") |> 
  dplyr::select(Antibody, Outcome, 
                "Variable" = variable, Method, "Mean" = mean, q5, q95) |> 
  dplyr::arrange(Antibody, Outcome) |>
  rename_variable(Antibody) |> 
  rename_variable(Outcome) |> 
  tidyr::nest(data = c(Outcome, Variable, Method, Mean, q5, q95))
  
  
coefs_tables_simple <-
  purrr::map2(coefs_ready_simple_sens$data, 
            coefs_ready_simple_sens$Antibody, 
            \(x,y) flextable::flextable(x) |> flextable::set_caption(y))

coefs_tables_simple

saveRDS(coefs_tables_simple,
        here::here("results/tables/coefs_tables_simple.rds")) 

## Interaction regression coefficients------------------------------------------

coefs_interaction_nocens <- 
  readRDS(here::here(
    "results/output/mod-res/no-censoring/coefs_interaction.Rds"
  )) |> 
  dplyr::mutate(Method = "No Censoring",
                mean = round(exp(as.numeric(mean)), digits = 2),
                q5 = round(exp(as.numeric(q5)), digits = 2),
                q95 = round(exp(as.numeric(q95)), digits = 2))

coefs_interaction_differentlod <- 
  readRDS(here::here(
    "results/output/mod-res/different-lod/coefs_interaction.rds"
  )) |> 
  dplyr::mutate(Method = "Different Lod",
                mean = round(exp(as.numeric(mean)), digits = 2),
                q5 = round(exp(as.numeric(q5)), digits = 2),
                q95 = round(exp(as.numeric(q95)), digits = 2))

coefs_interaction_cens <- 
  readRDS(here::here(
    "results/output/mod-res/coefs_interaction.rds"
  )) |> 
  dplyr::mutate(Method = "Censoring [Main]",
                mean = round(exp(as.numeric(mean)), digits = 2),
                q5 = round(exp(as.numeric(q5)), digits = 2),
                q95 = round(exp(as.numeric(q95)), digits = 2))

coefs_interaction_main <-
  coefs_interaction_cens |> 
  dplyr::mutate(variable = ifelse(
    variable == "alpha", "alpha", "beta"
  )) |> 
  tidyr::separate(Model, 
                  into = c("Antibody", "Outcome"), sep = "_", 
                  extra = "merge") |> 
  dplyr::select(Antibody, Outcome, 
                "Variable" = variable, "Mean" = mean, q5, q95) |> 
  dplyr::arrange(Antibody, 
                 Outcome) |>
  rename_variable(Antibody) |> 
  rename_variable(Outcome) 

coefs_table_int_main <-
  flextable::flextable(coefs_interaction_main) |> 
  flextable::set_caption("Exponentiated coeffeficients of all main censoring multivariable analysis models")

saveRDS(coefs_table_int_main,
        here::here("results/tables/coefs_table_int_main.rds")) 

coefs_interaction_comb <- 
  rbind(coefs_interaction_nocens, coefs_interaction_differentlod)

coefs_ready_interaction <- 
  coefs_interaction_comb |>  
  dplyr::mutate(variable = stringr::str_replace(
    variable, "\\[(\\d+)\\]", "_\\1"
    )) |> 
  tidyr::separate(Model, 
                  into = c("Antibody", "Outcome"), sep = "_", 
                  extra = "merge") |> 
  dplyr::select(Antibody, Outcome, 
                "Variable" = variable, Method, "Mean" = mean, q5, q95) |>
  rename_variable(Outcome) |> 
  rename_variable(Antibody) |> 
  dplyr::arrange(Outcome, Variable) |>
  tidyr::nest(data = c(Outcome, Variable, Method, Mean, q5, q95)) 


coefs_tables_interaction <-
  purrr::map2(coefs_ready_interaction$data, 
              coefs_ready_interaction$Antibody, 
              \(x,y) flextable::flextable(x) |> flextable::set_caption(y))

coefs_tables_interaction

saveRDS(coefs_tables_interaction,
        here::here("results/tables/coefs_tables_interaction.rds"))


# Titer range table-------------------------------------------------------------
mon_titer_ranges <- 
  mon_dat |> 
  dplyr::mutate(
    dplyr::across(dplyr::starts_with("prechal"), ~ exp(.x))
  ) |> 
  dplyr::select(dplyr::starts_with("prechal"), "trttrue") |> 
  dplyr::group_by(trttrue) |> 
  dplyr::summarise(pan_min= min(prechalpan),
                   pan_max = max(prechalpan),
                   iga_min= min(prechaliga),
                   iga_max = max(prechaliga),
                   igg_min= min(prechaligg),
                   igg_max = max(prechaligg),
                   pgm_min= min(prechalpgm),
                   pgm_max = max(prechalpgm)) |> 
  dplyr::mutate(study = "IN-Mon")

biv_titer_ranges <- 
  biv_dat |> 
  dplyr::mutate(
    dplyr::across(dplyr::starts_with("gii"), ~ exp(.x))
  ) |> 
  dplyr::select(dplyr::starts_with("gii"), "trttrue") |> 
  dplyr::group_by(trttrue) |> 
  dplyr::summarise(pan_min= min(giipan),
                   pan_max = max(giipan),
                   iga_min= min(giiiga),
                   iga_max = max(giiiga),
                   igg_min= min(giiigg),
                   igg_max = max(giiigg),
                   pgm_min= min(giipgm),
                   pgm_max = max(giipgm)) |> 
  dplyr::mutate(study = "IM-Biv")


titer_ranges_both <- 
  dplyr::bind_rows(mon_titer_ranges, biv_titer_ranges) 

saveRDS(titer_ranges_both,
        here::here("results/tables/titer_ranges_df.rds"))


titer_ranges_clean <-
  titer_ranges_both |> 
  dplyr::relocate(study, .before = everything()) |> 
  dplyr::mutate(
    dplyr::across(3:10, ~round(.x, digits = 2)), 
    `Pan-Ig` = paste0(pan_min, ", ", pan_max),
    "IgA" = paste0(iga_min, ", ", iga_max),
    "IgG" = paste0(igg_min, ", ", igg_max),
    `HBGA-Blocking` = paste0(pgm_min, ", ", pgm_max)
  ) |> 
  dplyr::select(!dplyr::ends_with("min") & !dplyr::ends_with("max")) |> 
  dplyr::arrange(trttrue) |> 
  dplyr::rename(c(
    "Study" = study,
    "Group" = trttrue
  ))

titer_ranges_tbl <- 
  flextable::flextable(titer_ranges_clean) 

saveRDS(titer_ranges_tbl, 
        file = here::here("results/tables/titer_ranges.rds"))

        