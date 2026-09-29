// Negative binomial regression with country random effect
// Country effects are averaged across multiple countries per observation
data {
  int<lower=1> N;                    // total number of observations
  array[N] int<lower=0> Y;          // response variable (count)
  int<lower=1> K;                   // number of population-level effects
  matrix[N, K] X;                   // population-level design matrix
  int<lower=1> Kc;                  // number of population-level effects after centering
  // country random effect with averaging across multiple countries per observation
  int<lower=1> N_countries;                                              // number of unique countries
  int<lower=1> N_country_entries;                                        // total length of flattened country index
  array[N_country_entries] int<lower=1, upper=N_countries> country_idx;  // country for each entry
  array[N] int<lower=1> country_start;                                   // start position in country_idx for obs n
  array[N] int<lower=1> country_end;                                     // end position in country_idx for obs n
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
  real Intercept;                    // intercept (on log scale, for centered predictors)
  vector[Kc] b;                     // regression coefficients
  real<lower=0> shape;              // neg-binomial shape (dispersion) parameter
  // country random effect (non-centered parameterisation)
  real<lower=0> sd_country;         // country-level SD
  vector[N_countries] z_country;    // standardised country effects
}
transformed parameters {
  vector[N_countries] r_country = sd_country * z_country;  // country effects
  // prior contributions to the log posterior
  real lprior = 0;
  lprior += normal_lpdf(Intercept | 0, 2.5);
  lprior += student_t_lpdf(sd_country | 3, 0, 2.5)
            - 1 * student_t_lccdf(0 | 3, 0, 2.5);  // half-t, truncation correction
  //lprior += normal_lpdf(b | 0, 1);
  //lprior += inv_gamma_lpdf(shape | 2, 2);
  
  // prior set 2 (sensitivity)
  //lprior += normal_lpdf(b | 0, 0.5);
  //lprior += gamma_lpdf(shape | 1, 0.1);
  
  // prior set 3 (sensitivity)
  lprior += normal_lpdf(b | 0, 2.5);
  lprior += inv_gamma_lpdf(shape | 1, 1);
}
model {
  // likelihood
  if (!prior_only) {
    // per-observation country offset: average of country effects for each obs
    vector[N] country_offset;
    for (n in 1:N) {
      int s = country_start[n];
      int e = country_end[n];
      country_offset[n] = mean(r_country[country_idx[s:e]]);
    }
    // linear predictor: log(mu) = Intercept + Xc * b + country_offset
    vector[N] mu = exp(Intercept + Xc * b + country_offset);
    target += neg_binomial_2_lpmf(Y | mu, shape);
  }
  // priors
  target += lprior;
  target += std_normal_lpdf(z_country);
}
generated quantities {
  // intercept on the original (uncentered) predictor scale
  real b_Intercept = Intercept - dot_product(means_X, b);
}
