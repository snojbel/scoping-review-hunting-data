// Bernoulli logistic regression with prior-set selection.
// The response is binary: 1 if the article covers any non-high-income
// territory, 0 otherwise. 
data {
  int<lower=1> N;
  array[N] int<lower=0, upper=1> Y;
  int<lower=1> K;
  matrix[N, K] X;
  int<lower=1> Kc;
  int prior_set;
  int prior_only;
}
transformed data {
  matrix[N, Kc] Xc;
  vector[Kc] means_X;
  for (i in 1:K) {
    means_X[i] = mean(X[, i]);
    Xc[, i] = X[, i] - means_X[i];
  }
}
parameters {
  real Intercept;
  vector[Kc] b;
}
transformed parameters {
  real lprior = 0;

  // priors set 1
  if (prior_set == 1) {
    lprior += normal_lpdf(Intercept | 0, 1.5);
    lprior += normal_lpdf(b | 0, 1);
  }

  // priors set 2 (sensitivity)
  if (prior_set == 2) {
    lprior += normal_lpdf(Intercept | 0, 1.5);
    lprior += normal_lpdf(b | 0, 0.5);
  }
  
  // priors set 3 (sensitivity)
  if (prior_set == 3) {
    lprior += normal_lpdf(Intercept | 0, 1.5);
    lprior += normal_lpdf(b | 0, 2.5);
  }
  
}
model {
  if (!prior_only) {
    target += bernoulli_logit_lpmf(Y | Intercept + Xc * b);
  }
  target += lprior;
}
generated quantities {
  real b_Intercept = Intercept - dot_product(means_X, b);

  vector[N] log_lik;
  array[N] int y_rep;
  {
    vector[N] mu = Intercept + Xc * b;
    for (n in 1:N) {
      log_lik[n] = bernoulli_logit_lpmf(Y[n] | mu[n]);
      y_rep[n]   = bernoulli_rng(inv_logit(mu[n]));
    }
  }
}
