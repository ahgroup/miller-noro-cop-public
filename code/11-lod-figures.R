################################### HEADER #####################################
### SCRIPT: Table generation                                                 ###
### AUTHOR: Savannah Miller                                                  ###
### PURPOSE: This script will create general descriptive figures and tables  ###
###          related to the limit of detection for each antibody.            ###
################################# END HEADER ###################################

# First steps-------------------------------------------------------------------

## Load packages---------------------------------------------------------------- 
library(here)
library(cmdstanr)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(ggplot2)
library(tidybayes)
library(gtsummary)
library(flextable)
library(patchwork)


## Load functions from `model-functions.R` script-------------------------------
source(here::here("code/model-functions.R"))

# Set ggplot2 theme
ggplot2::theme_set(theme_ms())



## Load data--------------------------------------------------------------------
### Initial data----------------------------------------------------------------
# Load monovalent vaccine study data
mon_dat <- readRDS(here::here("data/dat_mon.rds")) 

# Load bivalent vaccine study data
biv_dat <- readRDS(here::here("data/dat_biv.rds")) 


rename_rules <-
  c(
    "infect_protect" = "InfProt",
    "vord_protect" = "VorDProt",
    "pdi_protect" = "PDIProt",
    "vesikari" = "MVS",
    "prechalpan" = "GI.1(MonVac) Pan-Ig",
    "prechaligg" = "GI.1(MonVac) IgG",
    "prechaliga" = "GI.1(MonVac) IgA",
    "prechalpgm" = "GI.1(MonVac) HBGA",
    "giipan" = "GII.4(BivVac) Pan-Ig",
    "giiiga" = "GII.4(BivVac) IgA",
    "giiigg" = "GII.4(BivVac) IgG",
    "giipgm" = "GII.4(BivVac) HBGA",
    "nvpan" = "GI.1(BivVac) Pan-Ig",
    "nviga" = "GI.1(BivVac) IgA",
    "nvigg" = "GI.1(BivVac) IgG",
    "nvpgm" = "GI.1(BivVac) HBGA"    
  )

rename_variable <- function(data, column) {
  data |> 
    dplyr::mutate({{ column }} := dplyr::recode({{ column }}, !!!rename_rules))
}


# Figures-----------------------------------------------------------------------
# Histograms to show general distributions of log titers and raw minimum x
# values (in most cases, the limit of detection)
bivvac_hists <- 
  biv_dat |> 
  tidyr::pivot_longer(c(giipan, giiiga, giiigg, giipgm,
                        nvpan, nviga, nvigg, nvpgm),
                      values_to = "titer", names_to = "antibody") |> 
  dplyr::group_by(antibody) |> 
  dplyr::mutate(min = min(exp(titer)),
                logmin = min(titer),
                Vaccine = ifelse(vaccine == 0, "No", "Yes")) |> 
  rename_variable(antibody) |> 
  ggplot2::ggplot() +
  ggplot2::aes(x = titer, group = Vaccine, fill = Vaccine,
               color = Vaccine) +
  ggplot2::facet_wrap(~antibody, ncol = 2, scales = "free") +
  ggplot2::geom_histogram(alpha = 0.5) +
  ggplot2::ylim(c(0,45)) +
  ggplot2::geom_label(
  ggplot2::aes(x = logmin + 0.5, y = 40, 
               label = paste0("Min: ", round(min, 2))),
                color = "black", fill = "grey", alpha= 0.5, size = 3) +
  ggplot2::xlab("Log Titer") +
  ggplot2::ylab(NULL)

bivvac_hists

ggplot2::ggsave(
  here::here("results/figures/bivvac_hists.png"), bivvac_hists,
  height = 7, width = 8
)


monvac_hists <- 
  mon_dat |> 
  tidyr::pivot_longer(c(prechalpan, prechaliga, prechaligg, prechalpgm),
                      values_to = "titer", names_to = "antibody") |> 
  dplyr::group_by(antibody) |> 
  dplyr::mutate(min = min(exp(titer)),
                logmin = min(titer),
                Vaccine = ifelse(vaccine == 0, "No", "Yes")) |> 
  rename_variable(antibody) |> 
  ggplot2::ggplot() +
  ggplot2::aes(x = titer, group = Vaccine, fill = Vaccine,
               color = Vaccine) +
  ggplot2::facet_wrap(~antibody, ncol = 2, scales = "free") +
  ggplot2::geom_histogram(alpha = 0.5) +
  ggplot2::ylim(c(0,45)) +
  ggplot2::geom_label(
    ggplot2::aes(x = logmin + 0.5, y = 40, 
                 label = paste0("Min: ", round(min, 2))),
    color = "black", fill = "grey", alpha= 0.5, size = 3) +
  ggplot2::xlab("Log Titer") +
  ggplot2::ylab(NULL)

monvac_hists

ggplot2::ggsave(
  here::here("results/figures/monvac_hists.png"), monvac_hists,
  height = 5, width = 8
)

# Tables------------------------------------------------------------------------
## Tables to show values and counts of lowest titers to describe limits of 
# detection in each antibody. 
giipgm_lod_tab <- 
  biv_dat |> 
  dplyr::mutate(`GII.4 HBGA-blocking Titer` = exp(giipgm)) |> 
  dplyr::filter(`GII.4 HBGA-blocking Titer` <= 184) |> 
  count(`GII.4 HBGA-blocking Titer`) |> 
  flextable::flextable() 

saveRDS(giipgm_lod_tab,
        here::here("results/tables/giipgm_lod_tab"))


nvpgm_lod_tab <- 
  biv_dat |> 
  dplyr::mutate(`GI.1 HBGA-blocking Titer` = exp(nvpgm)) |> 
  dplyr::filter(`GI.1 HBGA-blocking Titer` <= 25) |> 
  count(`GI.1 HBGA-blocking Titer`) |> 
  flextable::flextable() 

saveRDS(nvpgm_lod_tab,
        here::here("results/tables/nvpgm_lod_tab"))

prechalpgm_lod_tab <- 
  mon_dat |> 
  dplyr::mutate(`GI.1 HBGA-blocking Titer` = exp(prechalpgm)) |> 
  dplyr::filter(`GI.1 HBGA-blocking Titer` <= 25) |> 
  count(`GI.1 HBGA-blocking Titer`) |> 
  flextable::flextable() 


saveRDS(prechalpgm_lod_tab,
        here::here("results/tables/prechalpgm_lod_tab"))

giiiga_lod_tab <- 
  biv_dat |> 
  dplyr::mutate(`GII.4 IgA Titer` = exp(giiiga)) |> 
  dplyr::filter(`GII.4 IgA Titer` <= 6.2) |> 
  count(`GII.4 IgA Titer`) |> 
  flextable::flextable() 

saveRDS(giiiga_lod_tab,
        here::here("results/tables/giiiga_lod_tab"))


nviga_lod_tab <- 
  biv_dat |> 
  dplyr::mutate(`GI.1 IgA Titer` = exp(nviga)) |> 
  dplyr::filter(`GI.1 IgA Titer` <= 6.2) |> 
  count(`GI.1 IgA Titer`) |> 
  flextable::flextable() 

saveRDS(nviga_lod_tab,
        here::here("results/tables/nviga_lod_tab"))

prechaliga_lod_tab <- 
  mon_dat |> 
  dplyr::mutate(`GI.1 IgA Titer` = exp(prechaliga)) |> 
  dplyr::filter(`GI.1 IgA Titer` <= 0.26) |> 
  count(`GI.1 IgA Titer`) |> 
  flextable::flextable() 


saveRDS(prechaliga_lod_tab,
        here::here("results/tables/prechaliga_lod_tab"))

giiigg_lod_tab <- 
  biv_dat |> 
  dplyr::mutate(`GII.4 IgG Titer` = exp(giiigg)) |> 
  dplyr::filter(`GII.4 IgG Titer` <= 3.2) |> 
  count(`GII.4 IgG Titer`) |> 
  flextable::flextable() 

saveRDS(giiigg_lod_tab,
        here::here("results/tables/giiigg_lod_tab"))


nvigg_lod_tab <- 
  biv_dat |> 
  dplyr::mutate(`GI.1 IgG Titer` = exp(nvigg)) |> 
  dplyr::filter(`GI.1 IgG Titer` <= 3.2) |> 
  count(`GI.1 IgG Titer`) |> 
  flextable::flextable() 

saveRDS(nvigg_lod_tab,
        here::here("results/tables/nvigg_lod_tab"))

prechaligg_lod_tab <- 
  mon_dat |> 
  dplyr::mutate(`GI.1 IgG Titer` = exp(prechaligg)) |> 
  dplyr::filter(`GI.1 IgG Titer` <= 0.1) |> 
  count(`GI.1 IgG Titer`) |> 
  flextable::flextable() 


saveRDS(prechaligg_lod_tab,
        here::here("results/tables/prechaligg_lod_tab"))






