 // Stan model for simple and interaction gamma poisson regression


// Input data
data {
	int<lower=0> N;
	int<lower=0> N_obs;
	array[N] int<lower=0, upper=12> y;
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

}

parameters{
     real alpha, beta;
     real<lower=0> phi;

	// x distribution parameters
     real x_mu;
    real <lower=0> x_sd;
      
	// Vector of censored x values
  array[N_cens] real<upper=LoD> x_cens;

}

model{

	vector[N] x;
  
  phi ~ student_t( 3, 0, 4 );
  beta ~ normal( 0 , prior_width );
  alpha ~ normal( 0 , prior_width );
	x_mu ~ student_t(3, 0, 2);
  x_sd ~ student_t(3, 0, 2);
  
  	// Likelihood updating
  x_obs ~ normal(x_mu, x_sd);
  x_cens ~ normal(x_mu, x_sd);
  x = to_vector(append_array(x_obs, x_cens));
  
	// And finally update the model for y.
  y ~ neg_binomial_2(exp(alpha + x * beta), phi);

}

generated quantities {
  // Predictions for new data
  array[new_N] real y_new_prob;
  for (n in 1:new_N) {
    y_new_prob[n] = exp(alpha + new_x[n] * beta);
  }

  // Predictions for existing data
  array[N] real p_hat;
  for (n in 1:N) {
    p_hat[n] = exp(alpha + new_x[n] * beta);
  }
  
  // Prior predictive checks 
  real phi_priors = student_t_rng(3, 0, 4);
  real alpha_priors = normal_rng(0, prior_width);
  real beta_priors = normal_rng(0, prior_width);
  //array[N] real y_sim = neg_binomial_2_rng(exp(alpha + x * beta), phi);
}
