################################### HEADER #####################################
### SCRIPT: Figure generation, no censoring                                  ###
### AUTHOR: Savannah Hammerton                                               ###
### PURPOSE: This script will . . .                                          ###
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


source(here::here("code/model-functions-no-censoring.R"))
# Set ggplot2 theme
ggplot2::theme_set(theme_ms())


## Load data--------------------------------------------------------------------
### Initial data----------------------------------------------------------------
# Load monovalent vaccine study data
mon_dat <- readRDS(here::here("data/dat_mon.rds")) 

# Load bivalent vaccine study data
biv_dat <- readRDS(here::here("data/dat_biv.rds")) 

### Results and diagnostics data------------------------------------------------
# Load all results and diagnostics data frames created in mod-fit.R script 
res <- list.files(here::here("results/output/mod-res/no-censoring"),
                  pattern = "\\.rds$")

res_list <- list()
for (i in 1:length(res)) {
  res_list[[i]] <- readr::read_rds(here::here("results",
                                              "output",
                                              "mod-res",
                                              "no-censoring",
                                              res[[i]]))
}

names(res_list) <- stringr::str_remove(res, ".rds")

### Predictions data------------------------------------------------------------

# Load all prediction data frames created in mod-fit.R script
predictions <- list.files(here::here("results/output/predictions/no-censoring"),
                          pattern = "\\.rds$")

prediction_list <- list()
for (i in 1:length(predictions)) {
  prediction_list[[i]] <- readr::read_rds(here::here("results",
                                                     "output",
                                                     "predictions",
                                                     "no-censoring",
                                                     predictions[[i]]))
}

names(prediction_list) <- stringr::str_remove(predictions, ".rds")

### Samples data----------------------------------------------------------------

# Load all samples data frames created in mod-fit.R script 
samples <- list.files(here::here("results/output/samples/no-censoring"),
                      pattern = "\\.rds$")

samples_list <- list()
for (i in 1:length(samples)) {
  samples_list[[i]] <- readr::read_rds(here::here("results",
                                                  "output",
                                                  "samples",
                                                  "no-censoring",
                                                  samples[[i]]))
}

names(samples_list) <- stringr::str_remove(samples, ".rds")

## Organize data---------------------------------------------------------------


# Now I need to reorganize the results from the lists of output into lists that
# match what need to be in separate plot grids 

#### Predictions----------------------------------------------------------------

# GI.1 simple models (monovalent study)
prechal_simple_models_unordered <- 
  c(prediction_list$df_preds_prechal_logistic_simple,
    prediction_list$df_preds_prechal_gamma_simple)
# Reorder the list to ensure the plot grid shows up correctly
prechal_simple_models <- 
  list(prechal_simple_models_unordered[c(
    1,5,3,7,2,6,4,8,9,11,10,12
  )]) |> 
  # Remove unneeded extra layer of list 
  purrr::list_flatten()

# GI.1 interaction models (bivalent study)
prechal_interaction_models_unordered <-
  c(prediction_list$df_preds_prechal_logistic_interaction,
    prediction_list$df_preds_prechal_gamma_interaction)
# Reorder the list to ensure the plot grid shows up correctly
prechal_interaction_models <- 
  list(prechal_interaction_models_unordered[c(
    1,5,3,7,2,6,4,8,9,11,10,12
  )]) |> 
  # Remove unneeded extra layer of list 
  purrr::list_flatten()


# GII.4 simple models (bivalent study)
gii_simple_models_unordered <- 
  c(prediction_list$df_preds_gii_logistic_simple,
                             prediction_list$df_preds_gii_gamma_simple)
# Reorder the list to ensure the plot grid shows up correctly
gii_simple_models <- 
  list(gii_simple_models_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list 
  purrr::list_flatten()

# GII.4 interaction models (bivalent study)
gii_interaction_models_unordered <- 
  c(prediction_list$df_preds_gii_logistic_interaction,
          prediction_list$df_preds_gii_gamma_interaction)
# Reorder the list to ensure the plot grid shows up correctly
gii_interaction_models <-
  list(gii_interaction_models_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GI.1 simple models (bivalent study)
nv_simple_models_unordered <- 
  c(prediction_list$df_preds_nv_logistic_simple,
    prediction_list$df_preds_nv_gamma_simple)
# Reorder the list to ensure the plot grid shows up correctly
nv_simple_models <- 
  list(nv_simple_models_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list 
  purrr::list_flatten()

# GI.1 interaction models (bivalent study)
nv_interaction_models_unordered <- 
  c(prediction_list$df_preds_nv_logistic_interaction,
    prediction_list$df_preds_nv_gamma_interaction)
# Reorder the list to ensure the plot grid shows up correctly
nv_interaction_models <-
  list(nv_interaction_models_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

#### Samples--------------------------------------------------------------------
# GI.1 interaction models (monovalent study)
prechal_interaction_samples_unordered <- 
  c(samples_list$samples_prechal_logistic_interaction,
    samples_list$samples_prechal_gamma_interaction)
# Reorder the list to ensure the plot grid shows up correctly
prechal_interaction_samples <-
  list(prechal_interaction_samples_unordered[c(
    1,5,3,7,2,6,4,8,9,11,10,12
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GII.4 interaction models (bivalent study)
gii_interaction_samples_unordered <- 
  c(samples_list$samples_gii_logistic_interaction,
    samples_list$samples_gii_gamma_interaction)
# Reorder the list to ensure the plot grid shows up correctly
gii_interaction_samples <-
  list(gii_interaction_samples_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GI.1 interaction models (bivalent study)
nv_interaction_samples_unordered <- 
  c(samples_list$samples_nv_logistic_interaction,
    samples_list$samples_nv_gamma_interaction)
# Reorder the list to ensure the plot grid shows up correctly
nv_interaction_samples <-
  list(nv_interaction_samples_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GI.1 simple models (monovalent study)
prechal_simple_samples_unordered <- 
  c(samples_list$samples_prechal_logistic_simple,
    samples_list$samples_prechal_gamma_simple)
# Reorder the list to ensure the plot grid shows up correctly
prechal_simple_samples <-
  list(prechal_simple_samples_unordered[c(
    1,5,3,7,2,6,4,8,9,11,10,12
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GII.4 simple models (bivalent study)
gii_simple_samples_unordered <- 
  c(samples_list$samples_gii_logistic_simple,
    samples_list$samples_gii_gamma_simple)
# Reorder the list to ensure the plot grid shows up correctly
gii_simple_samples <-
  list(gii_simple_samples_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# GI.1 simple models (bivalent study)
nv_simple_samples_unordered <- 
  c(samples_list$samples_nv_logistic_simple,
    samples_list$samples_nv_gamma_simple)
# Reorder the list to ensure the plot grid shows up correctly
nv_simple_samples <-
  list(nv_simple_samples_unordered[c(
    1,4,7,10,2,5,8,11,3,6,9,12,13,14,15,16
  )]) |> 
  # Remove unneeded extra layer of list
  purrr::list_flatten()

# Functions---------------------------------------------------------------------
# Define what each variable should be renamed as 
rename_rules <-
  c(
    "infect_protect" = "InfProt",
    "vord_protect" = "VorDProt",
    "pdi_protect" = "PDIProt",
    "vesikari" = "MVS",
    "prechalpan" = "GI.1 Pan-Ig",
    "prechaligg" = "GI.1 IgG",
    "prechaliga" = "GI.1 IgA",
    "prechalpgm" = "GI.1 HBGA",
    "giipan" = "GII.4 Pan-Ig",
    "giiiga" = "GII.4 IgA",
    "giiigg" = "GII.4 IgG",
    "giipgm" = "GII.4 HBGA",
    "nvpan" = "GI.1 Pan-Ig",
    "nviga" = "GI.1 IgA",
    "nvigg" = "GI.1 IgG",
    "nvpgm" = "GI.1 HBGA"    
  )
# Function to plot simple regression models 
plot_simple <- function(model, name) {
  # Extract and rename labels
  # Extracts part before the underscore
  x_label <- sub("_.*", "", name)
  # Extracts part after the first underscore
  y_label <- sub("^[^_]+_", "", name)  
  
  # Rename the labels using a helper function (optional)
  rename_labels <- function(label) {
    if (label %in% names(rename_rules)) {
      rename_rules[label]
    } else {
      label # Keep original if no match
    }
  }
  # Rename x label
  x_label <- rename_labels(x_label)
  # Rename y label
  y_label <- rename_labels(y_label)
  # Pull in data for model fit
  predicted_dat <- as.data.frame(model[[1]])
  # Pull in raw point data
  observed_dat <- model[[2]][[1]] 

  # Generate plot 
  plot <- 
    ggplot2::ggplot(predicted_dat) +
    ggplot2::aes(x = x, y = y) +
    ggplot2::geom_line() +
    ggplot2::geom_ribbon(alpha = 0.1,
                         ggplot2::aes(ymin = .lower, ymax = .upper)) +
    ggplot2::geom_jitter(data = observed_dat, height = 0.1, size = 2,
                         alpha = 0.5) +
    ggplot2::labs(x = x_label,
                  y = y_label)
  
  return(plot)

}

# Function to plot interaction regression models 
plot_interaction <- function(model, name) {
  # Extract and rename labels
  # Extracts part before the underscore
  x_label <- sub("_.*", "", name)
  # Extracts part after the first underscore
  y_label <- sub("^[^_]+_", "", name) 
  # Rename the labels using a helper function (optional)
  rename_labels <- function(label) {
    if (label %in% names(rename_rules)) {
      rename_rules[label]
    } else {
      label # Keep original if no match
    }
  }
  # Rename x label
  x_label <- rename_labels(x_label)
  # Rename y label
  y_label <- rename_labels(y_label)
  # Pull in data for model fit 
  predicted_dat <- as.data.frame(model[[1]])|> 
    dplyr::mutate(x2 = ifelse(x2 == 0, "No", "Yes"))
  # Pull in raw point data 
  observed_dat <- model[[2]][[1]] |> 
    dplyr::mutate(x2 = ifelse(x2 == 0, "No", "Yes"))
  
  # Generate plot 
  plot <- 
    ggplot2::ggplot(predicted_dat) +
    ggplot2::aes(x = x, y = y, 
                 group = x2, color = as.character(x2), 
                 shape = as.character(x2),
                 linetype = as.character(x2)) +
    ggplot2::geom_line(size = 0.75) +
    ggplot2::geom_ribbon(alpha = 0.05,
                         ggplot2::aes(ymin = .lower, ymax = .upper),
                         size = 0.1) +
    ggplot2::geom_jitter(data = observed_dat, height = 0.1, size = 2,
                         alpha = 0.5,
                         ggplot2::aes(x = x1)) +
    ggplot2::labs(x = x_label,
                  y = y_label,
                  color = "Vaccine Status",
                  shape = "Vaccine Status",
                  linetype = "Vaccine Status",
                  fill = "Vaccine Status") +
    ggplot2::theme(legend.position = "bottom") +
    ggplot2::scale_color_brewer(palette = "Dark2")
  
  return(plot)
  
}

plot_samples <- function(model, name) {
  # Extract and rename labels
  # Extracts part before the underscore
  x_label <- sub("_.*", "", name)
  # Extracts part after the first underscore
  y_label <- sub("^[^_]+_", "", name)  
  
  # Rename the labels using a helper function (optional)
  rename_labels <- function(label) {
    if (label %in% names(rename_rules)) {
      rename_rules[label]
    } else {
      label # Keep original if no match
    }
  }
  # Rename x label
  x_label <- rename_labels(x_label)
  # Rename y label
  y_label <- rename_labels(y_label)

  # Plot
  ggplot2::ggplot(
    model, 
    ggplot2::aes(x = sample, color = type, fill = type,
                 linetype = type)) +
    ggplot2::geom_density(alpha = 0.4) +
    ggplot2::labs(
      y = "Density",
      title = paste0(y_label, " ~ ", x_label),
      x = "Sample Value",
      color = "Type",
      fill = "Type",
      linetype = "Type"
    ) +
    ggplot2::scale_color_manual(values = c("prior" = "blue", "post" = "red")) +
    ggplot2::scale_fill_manual(values = c("prior" = "blue", "post" = "red")) +
    ggplot2::facet_wrap(~parameter, scales = "free", ncol = 2) +
    ggplot2::theme_minimal()
}



# Plot generation---------------------------------------------------------------

## Model predictions------------------------------------------------------------

# Bivalent vaccine study, gii.4 antibodies, simple models 
gii_simple_fig <- 
  purrr::imap(gii_simple_models, ~plot_simple(.x, .y)) |> 
  purrr::reduce(`+`) +
  plot_annotation(tag_levels = 'A') +
  patchwork::plot_layout(axis_titles = "collect")
gii_simple_fig
# Save figure 
ggplot2::ggsave(here::here("results/figures/no-censoring/gii_simple_fig.png"),
                gii_simple_fig, height = 8.5, width = 8.5)

# Bivalent vaccine study, gii.4 antibodies, interaction models
gii_int_fig <-
  purrr::imap(gii_interaction_models, ~plot_interaction(.x, .y)) |> 
  purrr::reduce(`+`) +
  plot_annotation(tag_levels = 'A') +
  patchwork::plot_layout(ncol = 4, guides = "collect",
                         axis_titles = "collect") &
  ggplot2::theme(legend.position = "bottom")
gii_int_fig
# Save figure
ggplot2::ggsave(here::here("results/figures/no-censoring/gii_int_fig.png"),
                gii_int_fig, height = 8.5, width = 8.5)

# Bivalent vaccine study, gi.1 antibodies, simple models 
nv_simple_fig <- 
  purrr::imap(nv_simple_models, ~plot_simple(.x, .y)) |> 
  purrr::reduce(`+`) +
  plot_annotation(tag_levels = 'A') +
  patchwork::plot_layout(axis_titles = "collect")
nv_simple_fig
# Save figure
ggplot2::ggsave(here::here("results/figures/no-censoring/nv_simple_fig.png"),
                nv_simple_fig, height = 8.5, width = 8.5)

# Bivalent vaccine study, gi.1 antibodies, interaction models
nv_int_fig <-
  purrr::imap(nv_interaction_models, ~plot_interaction(.x, .y)) |> 
  purrr::reduce(`+`) +
  plot_annotation(tag_levels = 'A') +
  patchwork::plot_layout(guides = "collect",
                         axis_titles = "collect") &
  ggplot2::theme(legend.position = "bottom") 
nv_int_fig
# Save figure 
ggplot2::ggsave(here::here("results/figures/no-censoring/nv_int_fig.png"),
                nv_int_fig, height = 8.5, width = 8.5)

# Monovalent vaccine study, gi.1 antibodies, simple models 
prechal_simple_fig <- 
  purrr::imap(prechal_simple_models, ~plot_simple(.x, .y)) |> 
  purrr::reduce(`+`) +
  plot_annotation(tag_levels = 'A') +
  patchwork::plot_layout(axis_titles = "collect")
prechal_simple_fig
# Save figure 
ggplot2::ggsave(here::here("results/figures/no-censoring/prechal_simple_fig.png"),
                prechal_simple_fig, height = 8.5, width = 8.5)

# Monovalent vaccine study, gi.1 antibodies, interaction models
prechal_int_fig <- 
  purrr::imap(prechal_interaction_models, ~plot_interaction(.x, .y)) |> 
  purrr::reduce(`+`) +
  plot_annotation(tag_levels = 'A') +
  patchwork::plot_layout(guides = "collect",
                         axis_titles = "collect") &
  ggplot2::theme(legend.position = "bottom")
prechal_int_fig
# Save figure 
ggplot2::ggsave(here::here("results/figures/no-censoring/prechal_int_fig.png"),
                prechal_int_fig, height = 8.5, width = 8.5)

## Prior/post sample comparisons------------------------------------------------
prechal_sim_sample_fig <- 
  purrr::imap(prechal_simple_samples, ~plot_samples(.x, .y)) |> 
  purrr::reduce(`+`) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

prechal_sim_sample_fig

# Save figure 
ggplot2::ggsave(here::here("results/figures/no-censoring/prechal_sim_sample_fig.png"),
                prechal_sim_sample_fig, height = 8.5, width = 10)

prechal_int_sample_fig <- 
  purrr::imap(prechal_interaction_samples, ~plot_samples(.x, .y)) |> 
  purrr::reduce(`+`) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

prechal_int_sample_fig

# Save figure 
ggplot2::ggsave(here::here("results/figures/no-censoring/prechal_int_sample_fig.png"),
                prechal_int_sample_fig, height = 8.5, width = 10)

gii_sim_sample_fig <- 
  purrr::imap(gii_simple_samples, ~plot_samples(.x, .y)) |> 
  purrr::reduce(`+`) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

gii_sim_sample_fig

# Save figure 
ggplot2::ggsave(here::here("results/figures/no-censoring/gii_sim_sample_fig.png"),
                gii_sim_sample_fig, height = 8.5, width = 10)

gii_int_sample_fig <- 
  purrr::imap(gii_interaction_samples, ~plot_samples(.x, .y)) |> 
  purrr::reduce(`+`) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

gii_int_sample_fig

# Save figure 
ggplot2::ggsave(here::here("results/figures/no-censoring/gii_int_sample_fig.png"),
                gii_int_sample_fig, height = 8.5, width = 10)

nv_sim_sample_fig <- 
  purrr::imap(nv_simple_samples, ~plot_samples(.x, .y)) |> 
  purrr::reduce(`+`) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

nv_sim_sample_fig

# Save figure 
ggplot2::ggsave(here::here("results/figures/no-censoring/nv_sim_sample_fig.png"),
                nv_sim_sample_fig, height = 8.5, width = 10)

nv_int_sample_fig <- 
  purrr::imap(nv_interaction_samples, ~plot_samples(.x, .y)) |> 
  purrr::reduce(`+`) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

nv_int_sample_fig

# Save figure 
ggplot2::ggsave(here::here("results/figures/no-censoring/nv_int_sample_fig.png"),
                nv_int_sample_fig, height = 8.5, width = 10)

