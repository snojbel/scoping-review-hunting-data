

data {
  int<lower=0> N_a;// Number of countries with articles
  int<lower=0> N; // Maximum number of articles possible
  array[N_a] int Nr_articles; // Number of articles in country
  vector[N_a] GDP; // GDP
  vector[N_a] NBI;
  vector[N_a] pop_est;
  real prior_mean;
  real prior_sd;
}

parameters {
  real intercept;
  real slope_gdp;
  real slope_nbi;
}

transformed parameters{
  vector[N_a] lambda;
  // Log-Linear model With population offset
  for(i in 1:N_a){
    lambda[i] = inv_logit(intercept + slope_gdp*GDP[i] + slope_nbi*NBI[i]);  //+ log(pop_est[i])
    }
}
  
model {
  // Priors;;
  intercept ~ normal(prior_mean, prior_sd);
  slope_gdp ~ normal(prior_mean , prior_sd);
  slope_nbi ~ normal(prior_mean , prior_sd);

  Nr_articles ~ binomial(N, lambda);
}


generated quantities {
  real<lower=0, upper=1> mean_gt;
  real<lower=0, upper=1> sd_gt;
  array[N_a] real nr_articles_predict;
  real mean_p;
  real sd_p;
  {
    nr_articles_predict = binomial_rng(N, lambda);;
    mean_gt = mean(nr_articles_predict) > mean(Nr_articles);
    sd_gt = sd(nr_articles_predict) > sd(Nr_articles);
    mean_p = mean(nr_articles_predict);
    sd_p = sd(nr_articles_predict);
  }
  
  vector[N_a] log_lik;
  for (n in 1:N_a) {
    // Calculate log density for each observation
    log_lik[n] = binomial_lpmf(Nr_articles[n] | N, lambda[n]);
  }
}





