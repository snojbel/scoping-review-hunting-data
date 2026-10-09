


data {
  int<lower=0> N_a;// Number of countries with articles
  int<lower=0> N; // Maximum number of articles (all articles included in the analysis)
  array[N_a] int Nr_articles; // Number of articles in country
  vector[N_a] GDP; // GDP
  vector[N_a] NBI;
  vector[N_a] pop_est;
  real prior_mean_s;
  real prior_mean_i;
  real prior_sd_s;
  real prior_sd_i;
  real prior_sd_sd;
  
}

parameters {
  real intercept;
  real slope_gdp;
  real slope_nbi;
  real <lower=0> beta;
}

transformed parameters{
  vector[N_a] lambda;
  // Log-Linear model Without population offset
  for(i in 1:N_a){
    lambda[i] = inv_logit(intercept + slope_gdp*GDP[i] + slope_nbi*NBI[i]);
    }
  
 
}
  
model {
 
  // Priors
  intercept ~ normal(prior_mean_i, prior_sd_i);
  slope_gdp ~ normal(prior_mean_s , prior_sd_s);
  slope_nbi ~ normal(prior_mean_s, prior_sd_s);
  beta  ~ exponential(prior_sd_sd);

  Nr_articles ~ beta_binomial(N, lambda*beta, (1-lambda)*beta);
}


generated quantities {
  real<lower=0, upper=1> mean_gt;
  real<lower=0, upper=1> sd_gt;
  array[N_a] real nr_articles_predict;
  real mean_p;
  real sd_p;
  {
    nr_articles_predict = beta_binomial_rng(N, lambda*beta, beta);
    mean_gt = mean(nr_articles_predict) > mean(Nr_articles);
    sd_gt = sd(nr_articles_predict) > sd(Nr_articles);
    mean_p = mean(nr_articles_predict);
    sd_p = sd(nr_articles_predict);
  }
 
  vector[N_a] log_lik;
  for (n in 1:N_a) {
    // Calculate log density for each observation
    log_lik[n] = beta_binomial_lpmf(Nr_articles[n] | N, lambda[n]*beta, (1-lambda[n])*beta);
  }
}



