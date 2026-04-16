
// Input data
data {
	int<lower=0> N;
	int<lower=0> N_obs;
	array[N] int<lower=0, upper=1> y;
	array[N_obs] real x_obs;
  real LoD;
 // setting prior width
  real<lower=0> prior_width;
 // New data for prediction
  int<lower=0> new_N; // Number of new data points
  array[new_N] real new_x; // New antibody 'x' observations for prediction
}

// Transformed data
// Computed from passed data
transformed data {
  // Number of censored and observed observations
  int<lower=0> N_cens = N - N_obs;

  // Combined array of both observed and censored x values
  array[N] real x;
  x[1:N_obs] = x_obs;
  x[(N_obs + 1):N] = rep_array(LoD, N_cens);  // Placeholder for censored values

}

// Model parameters
parameters {
	// Regression parameters
	real alpha, beta;
	
	// x distribution parameters
  real x_mu;
  real <lower=0> x_sd;


	// Vector of censored x values
  array[N_cens] real<upper=LoD> x_cens;
	
}

// The model
model {
	// Priors
	 beta ~ normal( 0 , prior_width);
   alpha ~ normal( 0 , prior_width);
	 x_mu ~ student_t(3, 0, 2);
   x_sd ~ student_t(3, 0, 2);

  // Likelihood updating
  x_obs ~ normal(x_mu, x_sd);
  x_cens ~ normal(x_mu, x_sd);

  // Combine the observed and censored data for modeling
  // Already combined in `x` in transformed data
  

	// And finally update the model for y.
		for (n in 1:N) {
  y[n] ~ bernoulli_logit(alpha + x[n] * beta);
  }
}

generated quantities {
  // Probability predictions for new data
  array[new_N] real y_new_prob;
  for (n in 1:new_N){
    y_new_prob[n] = inv_logit(alpha + new_x[n] * beta);
  }

  // Probability predictions for existing data
  array[N] real p_hat;
  for (n in 1:N) {
    p_hat[n] = inv_logit(alpha + x[n] * beta);
  }
  
  // Output the censored x values and their corresponding y probabilities
  // Only generate censored data if there are censored observations
  array[N_cens] real x_cens_pred;
  array[N_cens] real y_cens_pred; // Probabilities for censored x values

  if (N_cens > 0) {
    for (n in 1:N_cens) {
      x_cens_pred[n] = x_cens[n];
      y_cens_pred[n] = inv_logit(alpha + x_cens[n] * beta); // Predicted probability for censored x
    }
  }

  
  
  // Prior predictive checks
  real alpha_priors = normal_rng(0, prior_width);
  real beta_priors = normal_rng(0, prior_width);
  //array[N] real y_sim = bernoulli_logit_rng(alpha + x*beta);
}

