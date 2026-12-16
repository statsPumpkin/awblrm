data {
  int<lower=0> N;
  array[N] int<lower=0, upper=1> y;
  array[N] real x;                        // log(dose / reference dose)
  array[N] real<lower=0, upper=1> W;      // adaptive weights
  vector[2] prior_mean;                   // (mu_log_alpha, mu_log_beta)
  vector<lower=0>[2] prior_sd;            // (sd_log_alpha, sd_log_beta)
  real<lower=-1, upper=1> prior_corr;     // correlation between log_alpha and log_beta
}

transformed data {
  matrix[2, 2] prior_cov = diag_matrix(square(prior_sd));
  prior_cov[1, 2] = prior_corr * prior_sd[1] * prior_sd[2];
  prior_cov[2, 1] = prior_cov[1, 2];
}

parameters {
  vector[2] theta;                        // theta[1] = log_alpha, theta[2] = log_beta
}

model {
  theta ~ multi_normal(prior_mean, prior_cov);
  for (n in 1:N) {
    y[n] ~ bernoulli(W[n] * inv_logit(theta[1] + exp(theta[2]) * x[n]));
  }
}

generated quantities {
  real log_alpha = theta[1];
  real log_beta = theta[2];
}
