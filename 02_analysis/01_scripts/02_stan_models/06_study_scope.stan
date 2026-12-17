// generated with brms 2.23.0, modified to add country random effect
// with averaging across multiple countries per observation
data {
  int<lower=1> N;  // total number of observations
  array[N] int Y;  // response variable
  int<lower=2> nthres;  // number of thresholds
  int<lower=1> K;  // number of population-level effects
  matrix[N, K] X;  // population-level design matrix
  int<lower=1> Kc;  // number of population-level effects after centering
  // country random effect with averaging across multiple countries per observation
  int<lower=1> N_countries;                                              // number of unique countries
  int<lower=1> N_country_entries;                                        // total length of flattened country index
  array[N_country_entries] int<lower=1, upper=N_countries> country_idx;  // country for each entry
  array[N] int<lower=1> country_start;                                   // start position in country_idx for obs n
  array[N] int<lower=1> country_end;                                     // end position in country_idx for obs n
  int prior_set; // indicates which priors to use
  int prior_only;  // should the likelihood be ignored?
}
transformed data {
  matrix[N, Kc] Xc;  // centered version of X
  vector[Kc] means_X;  // column means of X before centering
  for (i in 1:K) {
    means_X[i] = mean(X[, i]);
    Xc[, i] = X[, i] - means_X[i];
  }
}
parameters {
  vector[Kc] b;  // regression coefficients
  ordered[nthres] Intercept;  // temporary thresholds for centered predictors
  // country random effect (non-centered parameterisation)
  real<lower=0> sd_country;         // country-level SD
  vector[N_countries] z_country;    // standardised country effects
}
transformed parameters {
  vector[N_countries] r_country = sd_country * z_country;  // country effects
  // prior contributions to the log posterior
  real lprior = 0;
  
  // priors set 1
  if (prior_set == 1) {
    lprior += normal_lpdf(b | 0, 1);
    lprior += student_t_lpdf(Intercept | 3, 0, 2.5);
    lprior += student_t_lpdf(sd_country | 3, 0, 2.5)
            - 1 * student_t_lccdf(0 | 3, 0, 2.5);
  }
  
  // priors set 2 (sensitivity)
  if (prior_set == 2) {
    lprior += normal_lpdf(b | 0, 0.5);
    lprior += student_t_lpdf(Intercept | 3, 0, 2.5);
    lprior += exponential_lpdf(sd_country | 1);
  }
  
  // priors set 3 (sensitivity)
  if (prior_set == 3) {
    lprior += normal_lpdf(b | 0, 2.5);
    lprior += student_t_lpdf(Intercept | 3, 0, 2.5);
    lprior += student_t_lpdf(sd_country | 3, 0, 2.5)
        - 1 * student_t_lccdf(0 | 3, 0, 2.5);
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
    // linear predictor with country offset
    vector[N] mu = Xc * b + country_offset;
    // note: cannot use ordered_logistic_glm_lpmf here because the GLM form
    // does not support a per-observation intercept offset; loop is required
    for (n in 1:N) {
      target += ordered_logistic_lpmf(Y[n] | mu[n], Intercept);
    }
  }
  // priors including constants
  target += lprior;
  target += std_normal_lpdf(z_country);
}
generated quantities {
  // compute actual thresholds
  vector[nthres] b_Intercept = Intercept + dot_product(means_X, b);
  
  // pointwise log-likelihood for LOO
  vector[N] log_lik;
  // posterior predictive replicate of the ordinal response (for PPCs)
  array[N] int y_rep;
  {
    vector[N] country_offset; // defined within {} so that it doesn't show up in the output
    for (n in 1:N) {
      int s = country_start[n];
      int e = country_end[n];
      country_offset[n] = mean(r_country[country_idx[s:e]]);
    }
    vector[N] mu = Xc * b + country_offset; // defined within {} so that it doesn't show up in the output
    for (n in 1:N) {
      log_lik[n] = ordered_logistic_lpmf(Y[n] | mu[n], Intercept);
      y_rep[n]   = ordered_logistic_rng(mu[n], Intercept);
    }
  }
}
