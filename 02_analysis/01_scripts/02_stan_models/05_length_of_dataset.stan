


data {
  int<lower=0> N_a;// Number of articles (observations)
  int<lower=0> N_c; // Number of countries
  int<lower=0> N_cl; // Length of country effect list
  array[N_a] real length_data; // Mean length of data set. 
  vector[N_a] GDP; // GDP
  vector[N_a] NBI; // NBI
  vector[N_a] year; //mean population estimation
  array[N_cl] int country_associations; //
  array[N_a] int<lower=1> country_start;  // start position in country_association for obs N_a
  array[N_a] int<lower=1> country_end;    // start position in country_association for obs N_a
  real prior_mean;
  real prior_sd_int;
  real prior_sd;
  real prior_sd_sd;
}

parameters {
  real intercept;
  real slope_gdp;
  real slope_nbi;
  real slope_year;
  real<lower = 0> sigma;
  vector[N_c] z_country;
  real<lower=0> country_sd;
}

transformed parameters{
  vector[N_a] mu;
  vector[N_c] r_country = z_country * country_sd;   //Each country's offset
  vector[N_a] country_offset;  //Each articles offset (mean of the different countries associated with it)
  
  for(i in 1:N_a){
    int start = country_start[i];
    int end = country_end[i];
    country_offset[i] = mean(r_country[country_associations[start:end]]);
    mu[i] = (intercept + 
            slope_gdp*GDP[i] + 
            slope_nbi*NBI[i] + 
            slope_year*year[i] +  
            country_offset[i]);    // + log(pop_est)
    
  }
}
  
model {
  
  // Priors
  intercept ~ normal(prior_mean, prior_sd_int);
  slope_gdp ~ normal(prior_mean , prior_sd);
  slope_nbi ~ normal(prior_mean, prior_sd); 
  slope_year ~ normal(prior_mean, prior_sd);
  sigma ~ exponential(prior_sd_sd);
  z_country ~ std_normal();  // as in the scope and complexity models
  country_sd ~ exponential(prior_sd_sd);
  
  // Model
  length_data ~ normal(mu, sigma);
}

generated quantities {
  int<lower=0, upper=1> mean_gt;
  int<lower=0, upper=1> sd_gt; 
  array[N_a] real length_pred;
  real mean_p;
  real sd_p;
  {
    length_pred = exp(normal_rng(mu, sigma));
    mean_gt = mean(length_pred) > mean(exp(to_vector(length_data)));  // length_pred is in years, length_data is log(years)
    sd_gt = sd(length_pred) > sd(exp(to_vector(length_data)));
    mean_p = mean(length_pred);
    sd_p = sd(length_pred);
  }
 
  
  vector[N_a] log_lik;
  for (n in 1:N_a) {
    // Calculate log density for each observation
    log_lik[n] = normal_lpdf(length_data[n] | mu[n], sigma);
  }
}

