


data {
  int<lower=0> N_a;// Number of countries with articles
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
  real <lower=0> beta_0;
}

transformed parameters{
  vector[N_a] lambda;
  // Log-Linear model Without population offset
  for(i in 1:N_a){
    lambda[i] = exp(intercept + slope_gdp*GDP[i] + slope_nbi*NBI[i]);  // + log(pop_est[i])
    }
}
  
model {
 
  // Priors
  intercept ~ normal(prior_mean_i, prior_sd_i);
  slope_gdp ~ normal(prior_mean_s , prior_sd_s);
  slope_nbi ~ normal(prior_mean_s, prior_sd_s);
  beta_0  ~ exponential(prior_sd_sd);

  Nr_articles ~ neg_binomial_2(lambda, beta_0);
}


generated quantities {
  real<lower=0, upper=1> mean_gt;
  real<lower=0, upper=1> sd_gt;
  array[N_a] real nr_articles_predict;
  real mean_p;
  real sd_p;
  {
    nr_articles_predict = neg_binomial_2_rng(lambda, beta_0);
    mean_gt = mean(nr_articles_predict) > mean(Nr_articles);
    sd_gt = sd(nr_articles_predict) > sd(Nr_articles);
    mean_p = mean(nr_articles_predict);
    sd_p = sd(nr_articles_predict);
  }
 
  vector[N_a] log_lik;
  for (n in 1:N_a) {
    // Calculate log density for each observation
    log_lik[n] = neg_binomial_2_lpmf(Nr_articles[n] | lambda[n], beta_0);
  }
}



