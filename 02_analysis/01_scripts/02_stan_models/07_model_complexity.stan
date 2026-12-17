// Beta-binomial regression with averaged country random effect.
// The complexity score is modelled as k successes out of K_max
// components. The linear predictor is on the logit scale (mean
// per-component probability); a precision parameter phi captures
// overdispersion relative to a plain binomial (phi -> infinity
// recovers the binomial).
functions {
  // Beta-binomial log-pmf in mean-precision parameterization.
  //   mu  in (0, 1): shared per-component success probability; the K_max components are treated as exchangeable
  //   phi > 0      : precision (larger phi => less overdispersion)
  real beta_binomial2_lpmf(int y, int trials, real mu, real phi) {
    return beta_binomial_lpmf(y | trials, mu * phi, (1 - mu) * phi);
  }
  // Beta-binomial RNG in the same mean-precision parameterization (for PPCs).
  int beta_binomial2_rng(int trials, real mu, real phi) {
    return beta_binomial_rng(trials, mu * phi, (1 - mu) * phi);
  }
}
data {
  int<lower=1> N;                                                        // total number of observations
  int<lower=1> K_max;                                                    // number of components (trials); pass 8
  array[N] int<lower=0, upper=K_max> Y;                                  // response variable (k of K_max)
  int<lower=1> K;                                                        // number of population-level effects
  matrix[N, K] X;                                                        // population-level design matrix
  int<lower=1> Kc;                                                       // number of population-level effects after centering
  // country random effect with averaging across multiple countries per observation
  int<lower=1> N_countries;                                             // number of unique countries
  int<lower=1> N_country_entries;                                       // total length of flattened country index
  array[N_country_entries] int<lower=1, upper=N_countries> country_idx; // country for each entry
  array[N] int<lower=1> country_start;                                  // start position in country_idx for obs n
  array[N] int<lower=1> country_end;                                    // end position in country_idx for obs n
  int prior_set; // indicates which priors to use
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
  real<lower=0> phi;                                                     // beta-binomial precision
  real<lower=0> sd_country;
  vector[N_countries] z_country;
}
transformed parameters {
  vector[N_countries] r_country = sd_country * z_country;
  // prior contributions to the log posterior
  real lprior = 0;

  // priors set 1
  if (prior_set == 1) {
    // logit-scale intercept: baseline log-odds a component is present
    lprior += normal_lpdf(Intercept | 0, 1.5);
    // log-odds slopes for centered covariates
    lprior += normal_lpdf(b | 0, 1);
    // half-normal on the logit-scale country random-effect SD
    lprior += normal_lpdf(sd_country | 0, 1)
              - 1 * normal_lccdf(0 | 0, 1);
    // precision: gamma(2, 0.1) spans near-binomial to overdispersed
    lprior += gamma_lpdf(phi | 2, 0.1);
  }

  // priors set 2 (sensitivity)
  if (prior_set == 2) {
    lprior += normal_lpdf(Intercept | 0, 1.5);
    lprior += normal_lpdf(b | 0, 0.5);
    lprior += exponential_lpdf(sd_country | 1);
    lprior += gamma_lpdf(phi | 2, 0.1);
  }
  
  // priors set 3 (sensitivity)
  if (prior_set == 3) {
    lprior += normal_lpdf(Intercept | 0, 1.5);
    lprior += normal_lpdf(b | 0, 2.5);
    lprior += normal_lpdf(sd_country | 0, 1)
            - 1 * normal_lccdf(0 | 0, 1);
    lprior += gamma_lpdf(phi | 2, 0.1);
  }
  
}
model {
  // likelihood including constants
  if (!prior_only) {
    // per-observation country offset: average of country effects for each obs
    vector[N] country_offset;
    for (n in 1:N) {
      int s = country_start[n];
      int e = country_end[n];
      country_offset[n] = mean(r_country[country_idx[s:e]]);
    }
    // logit-scale linear predictor -> shared per-component probability;
    // components within an article are exchangeable, and between-component
    // heterogeneity is absorbed by the overdispersion parameter phi
    vector[N] mu = inv_logit(Intercept + Xc * b + country_offset);
    for (n in 1:N) {
      target += beta_binomial2_lpmf(Y[n] | K_max, mu[n], phi);
    }
  }
  // priors including constants
  target += lprior;
  target += std_normal_lpdf(z_country);
}
generated quantities {
  real b_Intercept = Intercept - dot_product(means_X, b);

  // pointwise log-likelihood for LOO
  vector[N] log_lik;
  // posterior predictive replicate of the count response (for PPCs)
  array[N] int y_rep;
  {
    vector[N] country_offset; // defined within {} so that it doesn't show up in the output
    for (n in 1:N) {
      int s = country_start[n];
      int e = country_end[n];
      country_offset[n] = mean(r_country[country_idx[s:e]]);
    }
    vector[N] mu = inv_logit(Intercept + Xc * b + country_offset); // defined within {} so that it doesn't show up in the output
    for (n in 1:N) {
      log_lik[n] = beta_binomial2_lpmf(Y[n] | K_max, mu[n], phi);
      y_rep[n]   = beta_binomial2_rng(K_max, mu[n], phi);
    }
  }
}
