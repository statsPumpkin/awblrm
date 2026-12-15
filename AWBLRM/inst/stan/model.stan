data {
  int<lower=0> N;                              // number of patients
  array[N] int<lower=0, upper=1> y;            // observed DLT (1) or not (0)
  array[N] real dose;                          // dose level given
  array[N] real<lower=0, upper=1> W;           // adaptive weight
}

parameters {
  real<lower=0> beta;                          // slope of the dose-toxicity curve
  real alpha;                                  // intercept
}

model {
  beta ~ normal(0, 2);                         // half-normal, because beta > 0
  alpha ~ normal(0, 2);

  for (n in 1:N) {
    y[n] ~ bernoulli(W[n] * inv_logit(alpha + beta * dose[n]));   // weighted likelihood
  }
}
