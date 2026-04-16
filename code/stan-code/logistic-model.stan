// Stan model for simple and interaction logistic regression

//

// The input data consists of:
// N: positive scalar integer. The number of data records.
// y: real vector of length N. The vector of outcome observations.
// x: real vector of length N. The vector of predictor observations.
// p: positive scale integer. The number of x parameters (e.g. 1 for simple 
//    regression and 3 for interaction models.)
// u: real vector of length N. The vector of lower limits of detection.

data {
  // using either 1 or 3 paramters 'p' for simple or interaction regression
  int<lower=1> p; 
  // using sample size N specific to each dataset
  int<lower=0> N;
  // using antibody 'x' observations specific to each dataset
  matrix[N, p] x; 
  // using binary outcome 'y' specific to each dataset
  array[N] int<lower=0, upper=1> y; 
  // setting prior width
  real<lower=0> prior_width;
  // New data for prediction
  int<lower=0> new_N; // Number of new data points
  matrix[new_N, p] new_x; // New antibody 'x' observations for prediction
}
parameters {
  real alpha;
  vector[p] beta;
}
model {
  beta ~ normal( 0 , prior_width);
  alpha ~ normal( 0 , prior_width);
  y ~ bernoulli_logit(alpha + x * beta );
}

generated quantities {
  // Probability predictions for new data
  array[new_N] real y_new_prob;
  for (n in 1:new_N){
    y_new_prob[n] = inv_logit(alpha + dot_product(new_x[n], beta));
  }

  // Probability predictions for existing data
  array[N] real p_hat;
  for (n in 1:N) {
    p_hat[n] = inv_logit(alpha + dot_product(x[n], beta));
  }
  
  // Prior predictive checks
  real alpha_priors = normal_rng(0, prior_width);
  real beta_priors = normal_rng(0, prior_width);
  array[N] real y_sim = bernoulli_logit_rng(alpha + x*beta);
}
