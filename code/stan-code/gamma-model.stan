 // Stan model for simple and interaction gamma poisson regression
data {
    // using either 1 or 3 paramters 'p' for simple or interaction regression
  int<lower=1> p; 
    // using sample size N specific to each dataset
  int<lower=0> N;
      // using antibody 'x' observations specific to each dataset
  matrix[N, p] x; 
      // using vesikari outcome 'y' specific to each dataset
  array[N] int<lower=0, upper=12> y; 
    // setting prior width
  real<lower=0> prior_width;
    // New data for prediction
  int<lower=0> new_N; // Number of new data points
  matrix[new_N, p] new_x; // New antibody 'x' observations for prediction
}

parameters{
     real alpha;
     vector[p] beta;
     real<lower=0> phi;
}

model{
  phi ~ student_t( 3, 0, 4 );
  beta ~ normal( 0 , prior_width );
  alpha ~ normal( 0 , prior_width );
  y ~ neg_binomial_2(exp(alpha + x * beta), phi);
}

generated quantities {
  // Predictions for new data
  array[new_N] real y_new_prob;
  for (n in 1:new_N) {
    y_new_prob[n] = exp(alpha + dot_product(new_x[n], beta));
  }

  // Predictions for existing data
  array[N] real p_hat;
  for (n in 1:N) {
    p_hat[n] = exp(alpha + dot_product(x[n], beta));
  }
  
  // Prior predictive checks 
  real phi_priors = student_t_rng(3, 0, 4);
  real alpha_priors = normal_rng(0, prior_width);
  real beta_priors = normal_rng(0, prior_width);
  array[N] real y_sim = neg_binomial_2_rng(exp(alpha + x * beta), phi);
}
