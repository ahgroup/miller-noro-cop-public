################################### HEADER #####################################
### SCRIPT: Model functions, accounting for censoring                        ###
### AUTHOR: Savannah Miller                                                  ###
### PURPOSE: This script contains all the code needed to fit models and      ###
###          extract relevant results in the `mod-fit-censoring.R` I have    ###
###          separated the function generating code from the model running   ###
###          code for simplicity's sake, as the functions themselves take up ###
###          a lot of space. This script will be sourced in                  ###
###          `mod-fit-censoring.R` so all functions are in the environment at###
###          the beginning of the script. Any alterations to how the models  ###
###          arefit or what results are pulled should be made in this script ###
################################# END HEADER ###################################


# Functions---------------------------------------------------------------------
# Separate functions will be set for simple and interaction models. Within most
# functions, logistic and gamma poisson models will be differentiated simply by 
# input to the function arguments, except in the case of the actual model 
# fitting function.
# 
## Fitting models---------------------------------------------------------------


# Function to fit logistic regression models - this function will work for both
# the simple and interaction models, as the stan model includes the p 
# parameter that we define when we extract parameters in the function above
# The only thing this function needs passed to it is the data, unless you want
# to mess with things like the seed and chains 
fit_log <- function(data,
                    seed = 42, 
                    chains = 8, 
                    parallel_chains = 8, 
                    refresh = 500) {
  logistic_mod$sample(
    iter_warmup = 500,
    iter_sampling = 1000, 
    data = data,
    seed = seed,
    chains = chains,
    parallel_chains = parallel_chains,
    refresh = refresh)
}

fit_log_int <- function(data,
                    seed = 42, 
                    chains = 8, 
                    parallel_chains = 8, 
                    refresh = 500) {
  int_logistic_mod$sample(
    iter_warmup = 500,
    iter_sampling = 1000, 
    data = data,
    seed = seed,
    chains = chains,
    parallel_chains = parallel_chains,
    refresh = refresh)
}

# Fit gamma poisson regression models - as above, this function will work for 
# both the simple and interaction models, as the stan model includes the p 
# parameter that we define when we extract parameters in the function above
# The only thing this function needs passed to it is the data, unless you want
# to mess with things like the seed and chains 
fit_gamma <- function(data,
                      seed = 42, 
                      chains = 8, 
                      parallel_chains = 8, 
                      refresh = 500) {
  gamma_mod$sample(
    iter_warmup = 500,
    iter_sampling = 1000,
    data = data,
    seed = seed,
    chains = chains,
    parallel_chains = parallel_chains,
    refresh = refresh)
}

fit_gamma_int <- function(data,
                        seed = 42, 
                        chains = 8, 
                        parallel_chains = 8, 
                        refresh = 500) {
  int_gamma_mod$sample(
    iter_warmup = 500,
    iter_sampling = 1000, 
    data = data,
    seed = seed,
    chains = chains,
    parallel_chains = parallel_chains,
    refresh = refresh)
}

### Limit of detection functions------------------------------------------------
# This function will 
add_lod_column <- function(data) {
  if (!"ab" %in% colnames(data)) {
    stop("Column 'ab' not found in dataset.")
  }
  
  data |> 
    dplyr::mutate(
      LoD = dplyr::case_when(
        ab == "giipgm" ~ log(184),
        ab == "giiiga" ~ log(6.2),
        ab == "giiigg" ~ log(3.2),
        ab == "giipan" ~ log(1), #no real lower lod, putting 1 to get 0s
        ab == "nvpgm" ~ log(25),
        ab == "nviga" ~ log(6.2),
        ab == "nvigg" ~ log(3.2),
        ab == "nvpan" ~ log(1), #no real lower lod, putting 1 to get 0s
        ab == "prechalpgm" ~ log(25),
        ab == "prechaliga" ~ log(0.26),
        ab == "prechaligg" ~ log(1),
        ab == "prechalpan" ~ log(1),
        TRUE ~ NA_real_  # Fallback to prevent empty argument error
      )
    )
}


get_lod_value <- function(antibody) {
  lod_values <- c(
    giipgm = log(184),
    giiiga = log(6.2),
    giiigg = log(3.2),
    giipan = log(1),  # No real lower LoD, putting 1 to get 0s
    nvpgm  = log(25),
    nviga  = log(6.2),
    nvigg  = log(3.2),
    nvpan  = log(1),   # No real lower LoD, putting 1 to get 0s
    prechalpgm = log(25),
    prechaliga = log(0.26),
    prechaligg = log(1),
    prechalpan = log(1)
  )
  
  if (!antibody %in% names(lod_values)) {
    stop("Invalid antibody name.")
  }
  
  return(lod_values[[antibody]])
}



### Simple regression models----------------------------------------------------

# Getting data ready for modeling simple regression 
# Both logistic and gamma poisson
data_prep_simple <- function(data, model, ab) {
  
  # Define protection outcomes based on study type
  outcome_vars <- list(
    logistic_bivalent = c("infect_protect", "vord_protect", "pdi_protect"),
    logistic_monovalent = c("infect_protect", "pdi_protect"),
    gamma_poisson = "vesikari"
  )
  
  # Determine which outcome set to use
  outcomes <- if (model == "logistic") {
    if (ab != "prechal") outcome_vars$logistic_bivalent else outcome_vars$logistic_monovalent
  } else {
    outcome_vars$gamma_poisson
  }
  
  # Select relevant variables
  data_selected <- data |> 
    dplyr::select(contains(paste(ab)), dplyr::any_of(outcomes))
  
  # Pivot antibody variables
  data_long <- data_selected |> 
    tidyr::pivot_longer(paste0(ab, "pan"):paste0(ab, "pgm"), 
                        names_to = "ab", values_to = "x")
  
  if (model == "logistic") {
    # Pivot protection outcomes
    data_long <- data_long |> 
      tidyr::pivot_longer(all_of(outcomes), 
                          names_to = "outcome", values_to = "y")
  } else {
    # Rename Vesikari outcome and set outcome type
    data_long <- data_long |> 
      dplyr::rename(y = vesikari) |> 
      dplyr::mutate(outcome = "vesikari") |> 
      tidyr::drop_na()
  }
  
  # Add Limit of Detection (LoD) and Censoring
  data_long <- data_long |> 
    add_lod_column() |> 
    dplyr::mutate(
      cens = ifelse(x > LoD, 0, 1)  # Censored if x <= LoD
    ) |> 
    dplyr::arrange(cens)  # Arrange so non censored values come first
  
  # Create identifying variable and nest
  nested_dat <- data_long |> 
    dplyr::mutate(model = paste0(ab, "_", outcome)) |> 
    tidyr::nest(data = c(x, y, LoD, cens))  # Nest including new columns
  
  return(nested_dat)
}

# Creating a new matrix of antibody titers for predictions based on min and max
# of existing antibody titer columns; simple regression, both logistic and 
# gamma poisson 
# This function takes an input of the data frame (the nested ones generated in
# the data_prep_simple function), x, and the desired number of generated titer
# values, with a default of 500. The function returns a data frame with one 
# column, with generated titers ranging from the minimum to maximum observed
# titers in the input data, with as many rows as requested in the input

generate_new_matrix_simple <- function(x, n_values_per_column = 1000) {
  
  # Establish the minimum titer value
  min_val <- min(x[,1])
  # Establish the maximum titer value
  max_val <- max(x[,1])
  # Generate new titer values between min and max
  new_x <- seq(min_val, max_val, length.out = n_values_per_column)
  
  return(as.vector(new_x))
}

# Preparing model parameters and data for inputting into the stan model 
# This model takes an input of the previously nested datasets and returns a list
# with the x, y, N, p, new_x, and new_N values required in the stan code
prep_model_input_simple <- function(data, prior_width = 10) {
  x <- select(data, starts_with("x")) |> as.matrix()
  
  # Make sure x_obs is a vector, not a matrix
  x_obs <- data |> 
    dplyr::select(starts_with("x"), cens) |>  
    dplyr::filter(cens == 0) |>  
    dplyr::pull(starts_with("x"))  # Ensure we get a single column as a vector
  
  y <- pull(data, y)
  N <- nrow(data)
  N_obs <- length(x_obs)  # Since it's now a vector, use length()
  LoD <- data$LoD[1]
  new_x <- generate_new_matrix_simple(x)
  new_N <- length(new_x)

  out <- list(x = x,
              x_obs = x_obs,  # Now a vector
              y = y, 
              N = N, 
              N_obs = N_obs,
              LoD = LoD,  
              new_x = new_x, 
              new_N = new_N,
              prior_width = prior_width)

  return(out)
}


# Wrapper function - this function incorporates all the previous functions, 
# allowing us to only call one function to fit the models
model_wrap_simple <- function(data,
                              model, 
                              ab,
                              prior_width = 10,
                              seed = 42, 
                              chains = 4, 
                              parallel_chains = 4, 
                              refresh = 500) {
  # Prep data
  dat <-
    # call and run appropriate data prep function
    data_prep_simple(data, model, ab)
  # Get model input ready
  model_input <- 
    dat |> 
    dplyr::mutate(
      # Pass prior_width to prep_model_input_simple
      input = purrr::map(data, ~prep_model_input_simple(.x, prior_width))
    ) |> 
    dplyr::pull(input) |> 
    purrr::set_names(c(dat$model))
  # Fit appropriate models
  if (model == "logistic") { # logistic regression for binary outcomes
    model <- 
      purrr::map(model_input, fit_log)
  } else { # gamma poisson regression for score outcome
    model <- 
      purrr::map(model_input, fit_gamma) 
  }
  # Reassemble results into a list based on each model
  results <- purrr::pmap(list(dat$data, model_input, model),
                         ~list(data = ..1, model_input = ..2, model = ..3)) |> 
    purrr::set_names(c(dat$model))
  
  
  return(results)
}

### Interaction regression models-----------------------------------------------
data_prep_interaction <- function(data, model, ab, interaction_term = "vaccine") {
  
  # Define protection outcomes based on study type
  outcome_vars <- list(
    logistic_bivalent = c("infect_protect", "vord_protect", "pdi_protect"),
    logistic_monovalent = c("infect_protect", "pdi_protect"),
    gamma_poisson = "vesikari"
  )
  
  # Determine which outcome set to use
  outcomes <- if (model == "logistic") {
    if (ab != "prechal") outcome_vars$logistic_bivalent else outcome_vars$logistic_monovalent
  } else {
    outcome_vars$gamma_poisson
  }
  
  # Select relevant variables
  data_selected <- data |> 
    dplyr::select(contains(paste(ab)), 
                  dplyr::any_of(outcomes), 
                  paste0(interaction_term))
  
  # Pivot antibody variables
  data_long <- data_selected |> 
    tidyr::pivot_longer(paste0(ab, "pan"):paste0(ab, "pgm"), 
                        names_to = "ab", values_to = "x") |> 
    dplyr::rename("t" = paste0(interaction_term))  # Rename interaction term
    
  
  if (model == "logistic") {
    # Pivot protection outcomes
    data_long <- data_long |> 
      tidyr::pivot_longer(all_of(outcomes), 
                          names_to = "outcome", values_to = "y")
  } else {
    # Rename Vesikari outcome and set outcome type
    data_long <- data_long |> 
      dplyr::rename(y = vesikari) |> 
      dplyr::mutate(outcome = "vesikari") |> 
      tidyr::drop_na()
  }
  
  # Add Limit of Detection (LoD) and Censoring
  data_long <- data_long |> 
    add_lod_column() |> 
    dplyr::mutate(
      cens = ifelse(x > LoD, 0, 1)  # Censored if x1 ≤ LoD
    ) |> 
    dplyr::arrange(cens)  # Arrange so non censored values come first
  
  # Create identifying variable and nest
  nested_dat <- data_long |> 
    dplyr::mutate(model = paste0(ab, "_", outcome)) |> 
    tidyr::nest(data = c(x, t, y, LoD, cens))  # Nest including new columns
  
  return(nested_dat)
}


generate_new_matrix_interaction <- function(x, n_values_per_column = 1000) {
  
  # Create a matrix with the appropriate number of rows and 3 columns
  new_x <- matrix(NA, nrow = n_values_per_column * 2, ncol = 3)
  
  # Get the min and max values for x separately for each group
  min_val_placebo <- min(x[x[, 2] == 0, 1])  # t == 0
  max_val_placebo <- max(x[x[, 2] == 0, 1])  
  min_val_vaccine <- min(x[x[, 2] == 1, 1])  # t == 1
  max_val_vaccine <- max(x[x[, 2] == 1, 1])  
  
  # Generate new_x values separately for each group
  new_x_placebo <- seq(min_val_placebo, max_val_placebo, length.out = n_values_per_column)
  new_x_vaccine <- seq(min_val_vaccine, max_val_vaccine, length.out = n_values_per_column)
  
  # Assign the values to the matrix
  new_x[1:n_values_per_column, 1] <- new_x_placebo  # First half: placebo
  new_x[(n_values_per_column + 1):(2 * n_values_per_column), 1] <- new_x_vaccine  # Second half: vaccine
  
  # Assign new_t (group indicator)
  new_x[1:n_values_per_column, 2] <- 0  # Placebo group
  new_x[(n_values_per_column + 1):(2 * n_values_per_column), 2] <- 1  # Vaccine group
  
  # Compute new_z (interaction term)
  new_x[, 3] <- new_x[, 1] * new_x[, 2]  # Only nonzero for vaccine group
  
  # Assign column names
  colnames(new_x) <- c("new_x", "new_t", "new_z")
  
  return(new_x)
}


# Preparing model parameters and data for inputting into the stan model 
# This model takes an input of the previously nested datasets and returns a list
# with the x, y, N, p, new_x, and new_N values required in the stan code
prep_model_input_interaction <- function(data, prior_width = 10) {
  x_obs <- data |> 
    dplyr::select(starts_with("x"), cens) |>  
    dplyr::filter(cens == 0) |>  
    dplyr::pull(starts_with("x"))  # Ensure we get a single column as a vector
  
  # Extract variables correctly
  t <- data$t  # Directly pull `t`
  y <- data$y
  N <- nrow(data)
  N_obs <- length(x_obs)  
  LoD <- data$LoD[1]
  
  # Correctly structure x as a matrix with x and t as columns
  x <- cbind(data$x, data$t)
  
  # Correct call to generate_new_matrix_interaction()
  new_x <- generate_new_matrix_interaction(x)  # Pass full matrix
  
  # Length of new_x
  new_N <- nrow(new_x)
  
  # Build and return the list
  out <- list(
    x = x, 
    y = y, 
    N = N, 
    N_obs = N_obs,
    x_obs = x_obs,
    LoD = LoD,
    t = t,
    new_x = as.matrix(new_x), 
    new_N = new_N,
    prior_width = prior_width
  )
  
  return(out)
}

# NOTE: The model input prep and logistic and gamma poisson model fitting
# functions work the same for both the simple and interaction models, so we 
# will move straight to the wrapper function next 

model_wrap_interaction <- function(data,
                                   model, 
                                   ab,
                                   prior_width = 10,
                                   seed = 42, 
                                   chains = 4, 
                                   parallel_chains = 4, 
                                   refresh = 500) {
  # Prep data
  dat <-
    # call and run appropriate data prep function
    data_prep_interaction(data, model, ab)
  # Get model input ready
  model_input <- 
    dat |> 
    dplyr::mutate(
      # Pass prior_width to prep_model_input_simple
      input = purrr::map(data, ~prep_model_input_interaction(.x, prior_width))
    ) |> 
    dplyr::pull(input) |> 
    purrr::set_names(c(dat$model))
  # Fit appropriate models
  if (model == "logistic") { # logistic regression for binary outcomes
    model <- 
      purrr::map(model_input, fit_log_int)
  } else { # gamma poisson regression for score outcome
    model <- 
      purrr::map(model_input, fit_gamma_int) 
  }
  # Reassemble results into a list based on each model
  results <- purrr::pmap(list(dat$data, model_input, model),
                         ~list(data = ..1, model_input = ..2, model = ..3)) |> 
    purrr::set_names(c(dat$model))
  
  
  return(results)
}



## Pulling results--------------------------------------------------------------

### Simple regression models----------------------------------------------------

# Printing model results and diagnostics 
# Get the total number of divergent transitions (formatted as fraction of
# total samples), the minimum E-BFMI, tail ESS, and bulk ESS across all model
# parameters, and the maximum R_hat4 across all model parameters.
# Gets those diagnostics for each of the models.

model_res_simple <- function(model, name) {
  # Set seed
  set.seed(42)
  
  # Pull diagnostic summary from model 
  diag_sum <- 
    model$model$diagnostic_summary() |> as.data.frame()
  
  # Pull model summary 
  sum <- model$model$summary()
  
  coefficients <- 
    sum |> 
    dplyr::filter(variable %in% c("alpha", "beta")) |> 
    dplyr::select(variable, mean, sd, q5, q95) |> 
    dplyr::mutate(
      dplyr::across(2:5, \(x) sprintf("%.3f", x)),
      Model = name)

  
  # Pull out diagnostics
  diagnostics <- 
    tibble::tibble(
      "Model" = name,
      "N.Divergent" = paste0(max(diag_sum$num_divergent),
                             "/",
                             nrow(model$model$draws(format = "df"))),
      "MaxTreeDepth" = max(diag_sum$num_max_treedepth),
      "minE-BFMI" = min(diag_sum$ebfmi),
      "minESS(tail)" = min(sum$ess_tail, na.rm = TRUE),
      "minESS(bulk)" = min(sum$ess_bulk),
      "maxR_hat" = max(sum$rhat)
    ) |> 
    dplyr::mutate(
      dplyr::across(tidyselect::contains("ESS"), \(x) sprintf("%.0f", x)),
      dplyr::across(c(`minE-BFMI`, `maxR_hat`), \(x) sprintf("%.3f", x))
    ) 
  
  return(list(coefficients, diagnostics))
}



# Pull predictions of y based on antibodies (x), as generated in 
# `generate_new_matrix()` function defined above. This function will have two 
# arguments - one where we pass in the actual model (or list of models), and 
# one where we essentially pass the model again, but within the `names()`
# function, so we can keep track of which results go with which model. We will
# have one list output with two data frames inside - one with predictions for 
# the generated titers (gen_pred) and one with the actual observed titers and 
# outcomes (titer_dat) 
predictions_simple <- function(model_name, name) {
  # Set random seed
  set.seed(42)
  
  # Create a data frame for the observed antibody data
  titer_dat <- data.frame(
    x = as.vector(model_name$data$x),
    y = as.vector(model_name$data$y),
    LoD = as.vector(model_name$data$LoD),
    cens = as.vector(model_name$data$cens)
  )
  
  # Get number of generated titers from the passed model
  N <- as.integer(model_name$model_input$new_N)
  
  # Create a data frame for the generated (new) antibody data.
  gen_dat <- data.frame(
    new_x = 1:N,
    titer = as.vector(model_name$model_input$new_x)
  )
  
  # Convert model draws to a dataframe
  draws_df <- posterior::as_draws_df(model_name$model)
  
  # Generate predictions for the new (generated) antibody data.
  # Uses the spread_draws function to extract predicted values for the new_x
  # points. Then, it joins these predictions with the generated data frame
  # (gen_dat), converts the result to a tibble, and removes the new_x column
  # from the final output. Finally, it uses regex to pull information on the
  # antibodies and outcomes from the current model and add it to new variables.
  
  gen_pred <-
    draws_df |> 
    tidybayes::spread_draws(y_new_prob[new_x]) |>
    dplyr::group_by(new_x) |>
    dplyr::left_join(gen_dat, by = "new_x", relationship = "many-to-many") |>
    tibble::as_tibble() |>
    dplyr::select(-new_x) |>
    dplyr::mutate(ab = sub("^(.{6}).*$", "\\1", name),
                  outcome = sub("^[^_]*_", "", name))
  
  
  # Combine the generated predictions (gen_pred) and the observed predictions
  # (titer_pred) into a list.
  out <- list(
    gen_pred = gen_pred,
    #censored_pred,
    observed_dat = titer_dat
  )
  
  
  # Return the list containing both sets of results
  return(out)  
}

# Get predictions data ready for plotting
# This will take the list output from the `predictions()` function above and 
# turn it into a data frame usable for plotting - this will be what we save and
# load in the figure generation script 
pull_preds_simple <- function(predictions_list) {
  # Set random seed 
  set.seed(42)
  
  titer <- as.data.frame(predictions_list["gen_pred"])$gen_pred.ab[1]
  outcome <- as.data.frame(predictions_list["gen_pred"])$gen_pred.outcome[1]
  
  # Get data from generated titers ready for plotting 
  gen_plot <- 
    predictions_list$gen_pred |> 
    tibble::as_tibble() |> 
    dplyr::group_by(titer) |> 
    tidybayes::mean_hdci(y_new_prob) |> 
    dplyr::rename("x" = titer,
                  "y" = y_new_prob)
  
  # Get data from observed titers ready for plotting 
  observed <- 
    predictions_list["observed_dat"] |> 
    tibble::as_tibble() 
  
  
  return(list(gen_plot, observed))
  
  
} 

# Prior/posterior predictive checks
prior_post_simple <- function(model, name) {
  # Set random seed 
  set.seed(42)
  # Extract prior and posterior alpha samples
  prior_alpha_samples <- 
    model$model$draws(variables = "alpha_priors") |> 
    as.data.frame() |> 
    tidyr::pivot_longer(everything(), 
                        names_to = "draw", 
                        values_to = "sample") |> 
    dplyr::mutate(parameter = "alpha", type = "prior")
  
  post_alpha_samples <- 
    model$model$draws(variables = "alpha") |> 
    as.data.frame() |> 
    tidyr::pivot_longer(everything(), 
                        names_to = "draw", 
                        values_to = "sample") |> 
    dplyr::mutate(parameter = "alpha", type = "post")
  
  # Extract prior and posterior beta samples 
  prior_beta_samples <- 
    model$model$draws(variables = "beta_priors") |> 
    as.data.frame() |> 
    tidyr::pivot_longer(everything(), 
                        names_to = "draw", 
                        values_to = "sample") |> 
    dplyr::mutate(parameter = "beta", type = "prior")
  
  post_beta_samples <- 
    model$model$draws(variables = "beta") |> 
    as.data.frame() |> 
    tidyr::pivot_longer(everything(), 
                        names_to = "draw", 
                        values_to = "sample") |> 
    dplyr::mutate(parameter = "beta", type = "post")
  
  # Combine all samples
  combined_samples <- 
    bind_rows(prior_alpha_samples, post_alpha_samples, 
              prior_beta_samples, post_beta_samples) |> 
    dplyr::mutate(
      ab = sub("^(.{6}).*$", "\\1", name),
      outcome = sub("^[^_]*_", "", name)
    )
  
  return(combined_samples)
}

# Diagnostics 

### Interaction regression models-----------------------------------------------

# Printing model results and diagnostics 
# Get the total number of divergent transitions (formatted as fraction of
# total samples), the minimum E-BFMI, tail ESS, and bulk ESS across all model
# parameters, and the maximum R_hat4 across all model parameters.
# Gets those diagnostics for each of the models.

model_res_interaction <- function(model, name) {
  # Set random seed 
  set.seed(42)
  # Pull diagnostic summary from model 
  diag_sum <- 
    model$model$diagnostic_summary() |> as.data.frame()
  
  
  # Pull model summary 
  sum <- model$model$summary()
  
  
  vax_or <-
    model$model$draws(variables = c("beta_1", "beta_3"), format = "draws_df") |> 
    dplyr::mutate(beta_sum = beta_1 + beta_3) |> 
    tidybayes::mean_qi(beta_sum, .width = 0.95)
  
  coefficients <- 
    sum |> 
    dplyr::filter(variable %in% c("alpha", "beta_1", "beta_2", "beta_3")) |> 
    dplyr::select(variable, mean, sd, q5, q95) |> 
    dplyr::mutate(
      dplyr::across(2:5, \(x) sprintf("%.3f", x)),
      Model = name)
  
  # Combine diagnostic results 
  diagnostics <- 
    tibble::tibble(
      "Model" = name,
      "N.Divergent" = paste0(max(diag_sum$num_divergent),
                             "/",
                             nrow(model$model$draws(format = "df"))),
      "MaxTreeDepth" = max(diag_sum$num_max_treedepth),
      "minE-BFMI" = min(diag_sum$ebfmi),
      "minESS(tail)" = min(sum$ess_tail, na.rm = TRUE),
      "minESS(bulk)" = min(sum$ess_bulk, na.rm = TRUE),
      "maxR_hat" = max(sum$rhat, na.rm = TRUE)
    ) |> 
    dplyr::mutate(
      dplyr::across(tidyselect::contains("ESS"), \(x) sprintf("%.0f", x)),
      dplyr::across(c(`minE-BFMI`, `maxR_hat`), \(x) sprintf("%.3f", x))
    ) 
  
  return(list(coefficients, diagnostics, vax_or))
  
}


# Pull predictions of y based on antibodies (x), as generated in 
# `generate_new_matrix()` function defined above. This function will have two 
# arguments - one where we pass in the actual model (or list of models), and 
# one where we essentially pass the model again, but within the `names()`
# function, so we can keep track of which results go with which model. We will
# have one list output with two data frames inside - one with predictions for 
# the generated titers (gen_pred) and one with the actual observed titers and 
# outcomes (titer_dat) 
predictions_interaction <- function(model_name, name) {
  # Set random seed 
  set.seed(42)
  # Create a data frame for the observed antibody data
  titer_dat <- data.frame(
    x = as.vector(model_name$data$x),
    t = as.vector(model_name$data$t),
    y = as.vector(model_name$data$y)
  ) |> 
    dplyr::mutate(
      z = x*t
    )
  
  # Get number of generated titers from the passed model
  N <- as.integer(model_name$model_input$new_N)
  
  # Create a data frame for the generated (new) antibody data.
  gen_dat <- data.frame(
    new_x = 1:N,
    x = model_name$model_input$new_x[,1],
    t = model_name$model_input$new_x[,2],
    z = model_name$model_input$new_x[,3]
  )
  
  # Generate predictions for the new (generated) antibody data.
  # Uses the spread_draws function to extract predicted values for the new_x
  # points. Then, it joins these predictions with the generated data frame
  # (gen_dat), converts the result to a tibble, and removes the new_x column
  # from the final output. Finally, it uses regex to pull information on the
  # antibodies and outcomes from the current model and add it to new variables.
  
  gen_pred <-
    model_name$model |>
    tidybayes::spread_draws(y_new_prob[new_x]) |>
    dplyr::group_by(new_x) |>
    dplyr::left_join(gen_dat, by = "new_x", relationship = "many-to-many") |>
    tibble::as_tibble() |>
    dplyr::select(-new_x) |>
    dplyr::mutate(
      ab = sub("^(.{6}).*$", "\\1", name),
      outcome = sub("^[^_]*_", "", name)
    )
  
  # Combine the generated predictions (gen_pred) and the observed predictions
  # (titer_pred) into a list.
  out <- list(
    gen_pred = gen_pred,
    observed_dat = titer_dat
  )
  
  # Return the list containing both sets of results
  return(out)  
}

# Get predictions data ready for plotting
# This will take the list output from the `predictions()` function above and 
# turn it into a data frame usable for plotting - this will be what we save and
# load in the figure generation script 
pull_preds_interaction <- function(predictions_list, name) {
  # Set random seed 
  set.seed(42)
  antibody <- as.data.frame(predictions_list["gen_pred"])$gen_pred.ab[1]
  outcome <- as.data.frame(predictions_list["gen_pred"])$gen_pred.outcome[1]

  
  # Get data from generated titers ready for plotting 
  gen_plot <-
    predictions_list[["gen_pred"]] |>
    tibble::as_tibble() |>  
    dplyr::group_by(x, t) |> 
    tidybayes::mean_hdci(y_new_prob) |>
    dplyr::rename("y" = y_new_prob) |>
    dplyr::mutate(antibody = paste0(antibody),
                  outcome = paste0(outcome))
  
  # Get data from observed titers ready for plotting 
  observed <- 
    predictions_list["observed_dat"] |> 
    tibble::as_tibble() 
  
  
  return(list(gen_plot, observed))
  
  
} 

# Prior/posterior predictive checks
prior_post_interaction <- function(model, name) {
  # Set random seed 
  set.seed(42)
  # Extract prior and posterior alpha samples
  prior_alpha_samples <- 
    model$model$draws(variables = "alpha_priors") |> 
    as.data.frame() |> 
    tidyr::pivot_longer(everything(), 
                        names_to = "draw", 
                        values_to = "sample") |> 
    dplyr::mutate(parameter = "alpha", type = "prior")
  
  post_alpha_samples <- 
    model$model$draws(variables = "alpha") |> 
    as.data.frame() |> 
    tidyr::pivot_longer(everything(), 
                        names_to = "draw", 
                        values_to = "sample") |> 
    dplyr::mutate(parameter = "alpha", type = "post")
  
  # Extract prior beta samples and duplicate them for each beta parameter
  prior_beta_samples <- 
    model$model$draws(variables = "beta_priors") |> 
    as.data.frame() |> 
    tidyr::pivot_longer(everything(), 
                        names_to = "draw", 
                        values_to = "sample") |> 
    tidyr::uncount(3) |> # Repeat each prior sample 3 times
    dplyr::mutate(parameter = rep(c("beta1", "beta2", "beta3"), 
                                  each = n() / 3),
                  type = "prior")
  
  # Extract posterior beta samples for each beta parameter
  post_beta_samples <- 
    purrr::map_dfr(1:3, function(i) {
      model$model$draws(variables = paste0("beta_", i)) |> 
        as.data.frame() |> 
        tidyr::pivot_longer(everything(), 
                            names_to = "draw", 
                            values_to = "sample") |> 
        dplyr::mutate(parameter = paste0("beta", i), type = "post")
    })
  
  # Combine all samples
  combined_samples <- 
    bind_rows(prior_alpha_samples, post_alpha_samples, 
              prior_beta_samples, post_beta_samples) |> 
    dplyr::mutate(
      ab = sub("^(.{6}).*$", "\\1", name),
      outcome = sub("^[^_]*_", "", name)
    )
  
  return(combined_samples)
}


#' Basic plot theme for manuscript
#'
#' @param base_size base font size
#' @param text_size_strip size of text that goes over facets
#' @param text_size_axis_text size of axis tick text
#' @param text_size_axis_title size of axis label/title text
#' @param text_size_title size of plot title text
#' @param text_size_subtitle size of plot subtitle text
#' @param text_size_legend size of legend text
#' @param text_size_legend_title size of legend title text
#' @param text_size_caption size of plot caption text
#' @param font_family font to use in plot text, defaults to ggplot's base font
#' @param legend_position where the legend should go, bottom by default.
#' accepts any argument allowed by ggplot2.
#' @param panel_spacing_lines Amount of space in line units between faceted
#' panels.
#' @param margin_t Margin space above top of plot.
#' @param margin_r Margin space to the right of plot.
#' @param margin_b Margin space underneath the of plot.
#' @param margin_l Margin space to the left of plot.
#' @param ... Other arguments passed to \code{theme_minimal()}.
#'
#' @examples
#' \dontrun{
#' library(ggplot2)
#'
#' ggplot(iris, aes(Sepal.Length, Petal.Length)) +
#'     geom_point() +
#'     theme_ms()
#' }
#'
#' \dontrun{
#' ggplot2::theme_set(zlib::theme_ms())
#' }
#'
#' @export
theme_ms <- function(base_size = 12,
                     text_size_strip = 16,
                     text_size_axis_text = 12,
                     text_size_axis_title = 18,
                     text_size_title = 20,
                     text_size_subtitle = 16,
                     text_size_legend = 16,
                     text_size_legend_title = 18,
                     text_size_caption = 14,
                     font_family = "",
                     legend_position = "bottom",
                     panel_spacing_lines = 2,
                     margin_t = 6,
                     margin_r = 6,
                     margin_b = 6,
                     margin_l = 6,
                     ...) {
  
  # Make sure ggplot2 is installed
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package \"ggplot2\" must be installed to use this function.",
      call. = FALSE
    )
  }
  
  # Use theme_minimal() as a default
  ret <- ggplot2::theme_minimal(
    base_family = font_family,
    base_size = base_size,
    ...
  )
  
  # Everything that follows here is an update to a specific theme aspect. You
  # can customize any element listed in the documentation of `ggplot2::theme()`
  
  # WHITE background to prevent the annoying darkmode thingy
  ret$plot.background <- ggplot2::element_rect(
    fill = "white", color = "white"
  )
  
  ret$axis.text <- ggplot2::element_text(
    size = text_size_axis_text,
    color = "black"
  )
  
  ret$axis.title <- ggplot2::element_text(
    size = text_size_axis_title,
    color = "black"
  )
  
  ret$strip.text <- ggplot2::element_text(
    size = text_size_strip,
    color = "black",
    face = "bold"
  )
  
  ret$plot.subtitle <- ggplot2::element_text(
    size = text_size_subtitle,
    hjust = 0,
    margin = ggplot2::margin(b = 2)
  )
  
  ret$plot.title <- ggplot2::element_text(
    size = text_size_title,
    hjust = 0,
    margin = ggplot2::margin(b = 2, l = 2)
  )
  
  ret$plot.caption <- ggplot2::element_text(
    size = text_size_caption
  )
  
  ret$strip.text = ggplot2::element_text(
    size = 16, hjust = 0.5, margin = ggplot2::margin(b = 2, t = 2)
  )
  
  ret$panel.spacing <- ggplot2::unit(panel_spacing_lines, "lines")
  
  ret$legend.text <- ggplot2::element_text(
    size = 16,
    color = "black"
  )
  ret$legend.title = ggplot2::element_text(
    size = text_size_legend_title,
    color = "black"
  )
  
  ret$legend.position <- legend_position
  
  ret$legend.justification <- "center"
  
  ret$plot.margin <- ggplot2::margin(
    t = margin_t,
    r = margin_r,
    b = margin_b,
    l = margin_l
  )
  
  return(ret)
}
