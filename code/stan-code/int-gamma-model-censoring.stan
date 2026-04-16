
// Input data
data {
	int<lower=0> N;
	int<lower=0> N_obs;
	array[N] int<lower=0, upper=1> t;
	array[N] int<lower=0, upper=12> y;
	array[N_obs] real x_obs;
  real LoD;
 // setting prior width
  real<lower=0> prior_width;
 // New data for prediction
  int<lower=0> new_N; // Number of new data points
  matrix[new_N, 3] new_x;  // New data matrix with 3 columns: new_x, new_t, new_z
}

// Transformed data
// Computed from passed data
transformed data {
  // Number of censored and observed observations
  int<lower=0> N_cens = N - N_obs;
  
}

// Model parameters
parameters {
	// Regression parameters
	real alpha, beta_1, beta_2, beta_3;
	real<lower=0> phi;
	
	// x distribution parameters
  real x_mu;
  real <lower=0> x_sd;


	// Vector of censored x values
  array[N_cens] real<upper=LoD> x_cens;
	
}

// Transformed parameters
transformed parameters {
    array[N] real x;
    array[N] real z;

    // Assign observed x values
    for (n in 1:N_obs) {
        x[n] = x_obs[n];
    }

    // Assign censored x values from parameters
    for (n in 1:N_cens) {
        x[N_obs + n] = x_cens[n];
    }

    // Compute interaction term z = t * x
    for (n in 1:N) {
        z[n] = t[n] * x[n];
    }
}


// The model
model {
	// Priors
	 phi ~ student_t( 3, 0, 4 );
	 beta_1 ~ normal( 0 , prior_width);
	 beta_2 ~ normal( 0 , prior_width);
	 beta_3 ~ normal( 0 , prior_width);
   alpha ~ normal( 0 , prior_width);
	 x_mu ~ student_t(3, 0, 2);
   x_sd ~ student_t(3, 0, 2);

	// Likelihood for x
  x_obs ~ normal(x_mu, x_sd);
  x_cens ~ normal(x_mu, x_sd);
  // Combine the observed and censored data for modeling
  // Already combined in `x` in transformed data
  
		
	// And finally update the model for y.
		for (n in 1:N) {
  y[n] ~ neg_binomial_2(exp(alpha + x[n]*beta_1 + t[n]*beta_2 + z[n]*beta_3), phi);
  }

}

generated quantities {
  // Probability predictions for new data
    array[new_N] real y_new_prob;
    for (n in 1:new_N){
        y_new_prob[n] = 
        exp(alpha + new_x[n, 1] * beta_1 + new_x[n, 2] * beta_2 + new_x[n, 3] * beta_3);
    }

    // Probability predictions for existing data
    array[N] real p_hat;
    for (n in 1:N) {
        p_hat[n] = exp(alpha + x[n] * beta_1 + t[n] * beta_2 + z[n] * beta_3);
    }
    
  
   // Store imputed censored x values
  array[N_cens] real x_cens_pred;
  array[N_cens] real y_cens_pred;
  if (N_cens > 0) {
      for (n in 1:N_cens) {
          x_cens_pred[n] = x_cens[n];
          y_cens_pred[n] = inv_logit(alpha + x_cens[n] * beta_1 + t[N_obs + n] * beta_2 + (t[N_obs + n] * x_cens[n]) * beta_3);
      }
  }
  
  
  // Prior predictive checks
  real phi_priors = student_t_rng(3, 0, 4);
  real alpha_priors = normal_rng(0, prior_width);
  real beta_priors = normal_rng(0, prior_width);
  //array[N] real y_sim = bernoulli_logit_rng(alpha + x*beta);
}


