## ---------------------------
##
## Script name: GDP_number_of_articles.r
##
## Purpose of script: To investigate a correlation between GDP and number of articles published in a country.
##
## Author: Izabel Eriksson Reuterborg
##
## Date Created: 2026-03-09
##
## Copyright (c) Izabel Eriksson Reuterborg, 2026
## Email: erikssonizabel@gmail.com
##
## ---------------------------
##
## Notes:
##   
##
## ---------------------------

options(scipen = 6, digits = 4) # I prefer to view outputs in non-scientific notation

## ---------------------------

## libraries and packages: 

require(tidyverse)
require(ggplot2)
require(cmdstanr)
require(bayesplot)
require(loo)
require(gridExtra)
require(extrafont)

## Data Prep ---------------------------


nr_articles_data <- read.csv("01_data/02_clean/03_article_data/territory_summed_data.csv")
nr_articles_data$income <- as.factor(nr_articles_data$income)

#nr_articles_data <- nr_articles_data |> 
#  filter(!is.na(nr_articles_data$income))

nr_articles_data$income_lvl <- 0
nr_articles_data$income_lvl[which(nr_articles_data$income == "High income")] <- 4
nr_articles_data$income_lvl[which(nr_articles_data$income == "Upper middle income")] <- 3
nr_articles_data$income_lvl[which(nr_articles_data$income == "Lower middle income")] <- 2
nr_articles_data$income_lvl[which(nr_articles_data$income == "Low income")] <- 1

ggplot(nr_articles_data, aes(x = gdp_stan, y = nr_articles, colour = income))+
  geom_point()

ggplot(nr_articles_data, aes(x = gdp_stan, y = article_per_capita, colour = income))+
  geom_point()

level_means <- nr_articles_data |> 
  group_by(income) |> 
  summarise(mu = mean(nr_articles),
            n = n())

# Prior Check --------------------------------------------------------------------

intercept <- (rnorm(50, mean = 0, sd = 1.5))
slope <- (rnorm(50, mean = 0, sd = 1.5))

prior <- sapply(1:50, function(i) exp(intercept[i] + slope[i]*seq(-1, 3, length.out = 50)))
color <- rainbow(30)

plot(NULL, xlim = c(1, 50), ylim = c(0, 100))
for(i in 1:50) lines(x = 1:50, y = prior[,i], col = color[i])

prior_mean <-  0
prior_sd <-  1.5
prior_sd_sd <-  1

slope_gdp_p <- rnorm(8000, prior_mean, prior_sd)

d.prior <- data.frame(slope_gdp_p = slope_gdp_p)



# Poisson ----------------------------------------------------------------------

stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean = 0,
                  prior_sd = 1.5)



m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_gdp_nr_articles.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "mean_gt", "sd_gt"))


log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_pois <- loo(log_lik)
loo_pois

# Posterior preditive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = nr_articles)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

post <- fit$draws(format = "df")

hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles), col = "red")

plot(log(d.pred$nr_articles), log(d.pred$nr_articles_pred))
abline(a = 0, b = 1)


p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i]) + 0.5*(mean(post_nr_articles_pred[,i]== nr_articles_data$nr_articles[i]))
                })

hist(p_mid)

p_upper <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) <= nr_articles_data$nr_articles[i])
                   })
p_lower <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) < nr_articles_data$nr_articles[i])
                   })

p_interval <- data_frame(p_lower = p_lower,
                         p_upper = p_upper)
p_values <- data_frame(bins_low = seq(0, 0.9, by = 0.1),
                       bins_high = seq(0.1, 1, by = 0.1),
                       height = 0)


for(i in 1:nrow(p_interval)){
  
  for(h in 1:nrow(p_values)){
    overlap <- max(0, 
                   min(p_interval$p_upper[i], p_values$bins_high[h]) - 
                     max(p_interval$p_lower[i], p_values$bins_low[h]))
    prop <- overlap/0.1
    p_values$height[h] <- p_values$height[h] + prop
  }
}



plot(x = seq(0.05, 0.95, by = 0.1), p_values$height) 
barplot(p_values$height)


# Posterior checks
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp", "slope_nbi"))



# Negative binomial GDP + NBI ----------------------------------------------------------



stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 1.5,
                  prior_sd_i = 1.5,
                  prior_sd_sd = 1)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_01_gdp_nr_articles.stan")



fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta_0", "mean_gt", "sd_gt"))


log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_neg <- loo(log_lik)

loo_compare(loo_pois, loo_neg)

post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_nbi", "beta_0"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp", "slope_nbi"))


# Posterior predictive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))


hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles), col = "red")

plot(log(nr_articles_data$nr_articles), log(post_mean_nr_articles_pred))
abline(a = 0, b = 1)

par(mfrow = c(3,6))

for(i in 1:18){
  hist(unlist(post_nr_articles_pred[i]))
  abline(v = nr_articles_data$nr_articles[i], col = "red")
}

par(mfrow = c(1,1))


d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = nr_articles)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()


p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i]) + 0.5*(mean(post_nr_articles_pred[,i]== nr_articles_data$nr_articles[i]))
                })

hist(p_mid)

p_norm <- sapply(1:nrow(nr_articles_data), 
                 function(i){
                   mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i])
                 })

hist(p_norm)

p_upper <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) <= nr_articles_data$nr_articles[i])
                   })
p_lower <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) < nr_articles_data$nr_articles[i])
                   })

p_interval <- data_frame(p_lower = p_lower,
                         p_upper = p_upper)
p_values <- data_frame(bins_low = seq(0, 0.9, by = 0.1),
                       bins_high = seq(0.1, 1, by = 0.1),
                       height = 0)


for(i in 1:nrow(p_interval)){
  
  for(h in 1:nrow(p_values)){
  overlap <- max(0, 
                 min(p_interval$p_upper[i], p_values$bins_high[h]) - 
                   max(p_interval$p_lower[i], p_values$bins_low[h]))
  prop <- overlap/0.1
  p_values$height[h] <- p_values$height[h] + prop
  }
}
  


plot(x = seq(0.05, 0.95, by = 0.1), p_values$height) 
barplot(p_values$height)



# Mixed variance -------------------------------------------------------------



stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 1.5,
                  prior_sd_i = 1.5)


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_02_gdp_nr_articles.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta_0", "beta", "mean_gt", "sd_gt"))



# Posterior
post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp", "slope_nbi"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_neg_mix_var <- loo(log_lik)
loo_neg_mix_var

loo_compare(loo_pois, loo_neg, loo_neg_mix_var)


# Posterior predictive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))


hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles), col = "red")

plot(log(nr_articles_data$nr_articles), log(post_mean_nr_articles_pred))
abline(a = 0, b = 1)


d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = nr_articles)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()


p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i]) + 0.5*(mean(post_nr_articles_pred[,i]== nr_articles_data$nr_articles[i]))
                })

hist(p_mid)

p_upper <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) <= nr_articles_data$nr_articles[i])
                   })
p_lower <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) < nr_articles_data$nr_articles[i])
                   })

p_interval <- data_frame(p_lower = p_lower,
                         p_upper = p_upper)
p_values <- data_frame(bins_low = seq(0, 0.9, by = 0.1),
                       bins_high = seq(0.1, 1, by = 0.1),
                       height = 0)


for(i in 1:nrow(p_interval)){
  
  for(h in 1:nrow(p_values)){
    overlap <- max(0, 
                   min(p_interval$p_upper[i], p_values$bins_high[h]) - 
                     max(p_interval$p_lower[i], p_values$bins_low[h]))
    prop <- overlap/0.1
    p_values$height[h] <- p_values$height[h] + prop
  }
}



plot(x = seq(0.05, 0.95, by = 0.1), p_values$height) 
barplot(p_values$height)


# Restricted variance ---------------------------------------------------------

stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_stan,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 3,
                  prior_sd_i = 3)


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_03_gdp_nr_articles.stan")



fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta", "mean_gt", "sd_gt"))



# Posterior
post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp", "slope_nbi"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_neg_fix_var <- loo(log_lik)
loo_neg_fix_var


loo_compare(loo_pois, loo_neg, loo_neg_mix_var, loo_neg_fix_var)
loo_compare(loo_neg, loo_neg_fix_var)

# Posterior predictive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))

hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles), col = "red")

plot(log(nr_articles_data$nr_articles), log(post_mean_nr_articles_pred))
abline(a = 0, b = 1)


d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = log(nr_articles+1))) +
  geom_point() +
  geom_point(aes(y = log(nr_articles_pred+1)), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = log(nr_articles_data_low+1), ymax = log(nr_articles_data_high+1)),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()


p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i]) + 0.5*(mean(post_nr_articles_pred[,i]== nr_articles_data$nr_articles[i]))
                })

hist(p_mid)

p_upper <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) <= nr_articles_data$nr_articles[i])
                   })
p_lower <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) < nr_articles_data$nr_articles[i])
                   })

p_interval <- data_frame(p_lower = p_lower,
                         p_upper = p_upper)
p_values <- data_frame(bins_low = seq(0, 0.9, by = 0.1),
                       bins_high = seq(0.1, 1, by = 0.1),
                       height = 0)

for(i in 1:nrow(p_interval)){
  
  for(h in 1:nrow(p_values)){
    overlap <- max(0, 
                   min(p_interval$p_upper[i], p_values$bins_high[h]) - 
                     max(p_interval$p_lower[i], p_values$bins_low[h]))
    prop <- overlap/0.1
    p_values$height[h] <- p_values$height[h] + prop
  }
}



plot(x = seq(0.05, 0.95, by = 0.1), p_values$height) 
barplot(p_values$height)


# Removing predictors  ------------------------------------------------------------

# Removing NBI



stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_sd_s = 1.5,
                  prior_sd_sd = 1,
                  prior_mean_sd = 0)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_04_gdp_nr_articles.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "beta_0", "mean_gt", "sd_gt"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_neg_gdp <- loo(log_lik)
loo_neg_gdp

loo_compare(loo_neg, loo_neg_gdp)

post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp"))
mcmc_areas(post, pars = c( "slope_gdp", "beta_0"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp"))



# Posterior preditive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)


hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles), col = "red")

plot(log(nr_articles_data$nr_articles), log(post_mean_nr_articles_pred))
abline(a = 0, b = 1)


ggplot(data = d.pred, aes(x = gdp, y = nr_articles)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()


p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i]) + 0.5*(mean(post_nr_articles_pred[,i]== nr_articles_data$nr_articles[i]))
                })

hist(p_mid)



p_upper <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) <= nr_articles_data$nr_articles[i])
                   })
p_lower <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) < nr_articles_data$nr_articles[i])
                   })

p_interval <- data_frame(p_lower = p_lower,
                         p_upper = p_upper)
p_values <- data_frame(bins_low = seq(0, 0.9, by = 0.1),
                       bins_high = seq(0.1, 1, by = 0.1),
                       height = 0)


for(i in 1:nrow(p_interval)){
  
  for(h in 1:nrow(p_values)){
    overlap <- max(0, 
                   min(p_interval$p_upper[i], p_values$bins_high[h]) - 
                     max(p_interval$p_lower[i], p_values$bins_low[h]))
    prop <- overlap/0.1
    p_values$height[h] <- p_values$height[h] + prop
  }
}



plot(x = seq(0.05, 0.95, by = 0.1), p_values$height) 
barplot(p_values$height)



# Removing GDP

stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 1.5,
                  prior_sd_i = 1.5,
                  prior_sd_sd = 1)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_05_gdp_nr_articles.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_nbi", "beta_0", "mean_gt", "sd_gt"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_neg_nbi <- loo(log_lik)
loo_neg_nbi

loo_compare(loo_neg, loo_neg_gdp,loo_neg_nbi)

post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_nbi"))
mcmc_areas(post, pars = c( "slope_nbi", "beta_0"))
mcmc_pairs(post, pars = c("intercept", "slope_nbi"))



# Posterior predictive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))

hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles), col = "red")

plot(log(nr_articles_data$nr_articles), log(post_mean_nr_articles_pred))
abline(a = 0, b = 1)

d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = nbi, y = nr_articles)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()


p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i]) + 0.5*(mean(post_nr_articles_pred[,i]== nr_articles_data$nr_articles[i]))
                })

hist(p_mid)

p_upper <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) <= nr_articles_data$nr_articles[i])
                   })
p_lower <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) < nr_articles_data$nr_articles[i])
                   })

p_interval <- data_frame(p_lower = p_lower,
                         p_upper = p_upper)
p_values <- data_frame(bins_low = seq(0, 0.9, by = 0.1),
                       bins_high = seq(0.1, 1, by = 0.1),
                       height = 0)


for(i in 1:nrow(p_interval)){
  
  for(h in 1:nrow(p_values)){
    overlap <- max(0, 
                   min(p_interval$p_upper[i], p_values$bins_high[h]) - 
                     max(p_interval$p_lower[i], p_values$bins_low[h]))
    prop <- overlap/0.1
    p_values$height[h] <- p_values$height[h] + prop
  }
}



plot(x = seq(0.05, 0.95, by = 0.1), p_values$height) 
barplot(p_values$height)


# Zero-inflated negative binomial ----------------------------------------------

stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 3,
                  prior_sd_i = 3)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_06_gdp_nr_articles.stan")



fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "theta", "slope_gdp", "slope_nbi", "beta_0", "mean_gt", "sd_gt"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_neg_0 <- loo(log_lik)
loo_neg_0

loo_compare(loo_neg, loo_neg_0)

post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_nbi", "beta_0"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp", "slope_nbi"))



# Posterior predictive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))

hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles), col = "red")

plot(log(nr_articles_data$nr_articles), log(post_mean_nr_articles_pred))
abline(a = 0, b = 1)

d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = log(nr_articles+1))) +
  geom_point() +
  geom_point(aes(y = log(nr_articles_pred+1)), col = "blue", alpha = 0.4)+
  #geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
  #               col = "blue", alpha = 0.2) +
  theme_minimal()

hist(d.pred$nr_articles, breaks = seq(min(d.pred$nr_articles), max(d.pred$nr_articles), length.out = max(d.pred$nr_articles)))

p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i]) + 0.5*(mean(post_nr_articles_pred[,i]== nr_articles_data$nr_articles[i]))
                })


p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i])
                })
hist(p_mid)

p_upper <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) <= nr_articles_data$nr_articles[i])
                   })
p_lower <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) < nr_articles_data$nr_articles[i])
                   })

p_interval <- data_frame(p_lower = p_lower,
                         p_upper = p_upper)
p_values <- data_frame(bins_low = seq(0, 0.9, by = 0.1),
                       bins_high = seq(0.1, 1, by = 0.1),
                       height = 0)


for(i in 1:nrow(p_interval)){
  
  for(h in 1:nrow(p_values)){
    overlap <- max(0, 
                   min(p_interval$p_upper[i], p_values$bins_high[h]) - 
                     max(p_interval$p_lower[i], p_values$bins_low[h]))
    prop <- overlap/0.1
    p_values$height[h] <- p_values$height[h] + prop
  }
}



plot(x = seq(0.05, 0.95, by = 0.1), p_values$height) 
barplot(p_values$height)


# Log normal-poisson model ------------------------------------------------------


stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = log(nr_articles_data$pop_est),
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 10,
                  prior_sd_i = 10)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_07_gdp_nr_articles.stan")



fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta_0", "mean_gt", "sd_gt"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_log_pois <- loo(log_lik)
loo_log_pois

loo_compare(loo_neg, loo_log_pois)

post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_nbi", "beta_0"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp", "slope_nbi"))



# Posterior preditive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))


hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles), col = "red")

plot(log(nr_articles_data$nr_articles), log(post_mean_nr_articles_pred))
abline(a = 0, b = 1)

d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = nr_articles)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()


p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i]) + 0.5*(mean(post_nr_articles_pred[,i]== nr_articles_data$nr_articles[i]))
                })



hist(p_mid)

p_upper <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) <= nr_articles_data$nr_articles[i])
                   })
p_lower <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) < nr_articles_data$nr_articles[i])
                   })

p_interval <- data_frame(p_lower = p_lower,
                         p_upper = p_upper)
p_values <- data_frame(bins_low = seq(0, 0.9, by = 0.1),
                       bins_high = seq(0.1, 1, by = 0.1),
                       height = 0)


for(i in 1:nrow(p_interval)){
  
  for(h in 1:nrow(p_values)){
    overlap <- max(0, 
                   min(p_interval$p_upper[i], p_values$bins_high[h]) - 
                     max(p_interval$p_lower[i], p_values$bins_low[h]))
    prop <- overlap/0.1
    p_values$height[h] <- p_values$height[h] + prop
  }
}



plot(x = seq(0.05, 0.95, by = 0.1), p_values$height) 
barplot(p_values$height)



# Log Normal ------------------------------------------------------------


stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = (nr_articles_data$nr_articles),
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 3,
                  prior_sd_i = 3)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_08_gdp_nr_articles.stan")



fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta_0", "mean_gt", "sd_gt"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_norm <- loo(log_lik)
loo_norm

loo_compare(loo_norm, loo_neg)

post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_nbi", "beta_0"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp", "slope_nbi"))



# Posterior preditive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))

hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles), col = "red")

plot(nr_articles_data$nr_articles, (post_mean_nr_articles_pred))
abline(a = 0, b = 1)

d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = nr_articles)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()



p <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i])
                })
hist(p)




# Log transformation -------------------------------------------------

nr_articles_data <- nr_articles_data |> 
  mutate(nr_articles_arc = (nr_articles + sqrt((nr_articles)^2 + 1))) |> 
  mutate(nr_articles_log = log(nr_articles+1)) |> 
  mutate(nr_articles_per_capita_log = log(article_per_capita+1))


plot(nr_articles_data$gdp_stan, nr_articles_data$nr_articles_arc)
plot(nr_articles_data$gdp_stan, nr_articles_data$nr_articles_log)
plot(nr_articles_data$gdp_stan, nr_articles_data$nr_articles_per_capita_arc)
plot(nr_articles_data$gdp_stan, nr_articles_data$nr_articles_per_capita_log)

stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles_arc,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  area = nr_articles_data$size_stan,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 10,
                  prior_sd_i = 10)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_10_gdp_nr_articles.stan")



fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta", "mean_gt", "sd_gt"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_gam <- loo(log_lik)
loo_gam

loo_compare(loo_gam, loo_neg)

post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_areas(post, pars = c("slope_gdp", "slope_nbi", "beta"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp", "slope_nbi"))



# Posterior predictive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))

hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles), col = "red")

plot(nr_articles_data$nr_articles, post_mean_nr_articles_pred)
abline(a = 0, b = 1)

d.pred <- data.frame(
  country = nr_articles_data$gdp_country_name,
  nr_articles_log = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = nr_articles_log)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = nr_articles_pred, label = country)) +
  geom_point()+
  geom_text()+
  geom_point(aes(y = nr_articles_log), col = "red", alpha = 0.4)




p_norm <- sapply(1:nrow(nr_articles_data), 
                 function(i){
                   mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles_arc[i])
                 })

hist(p_norm)


# Normal with standardization transformation -----------------------------------------------

stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles_arc,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  area = nr_articles_data$size_stan,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 10,
                  prior_sd_i = 10)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_11_gdp_nr_articles.stan")



fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta", "mean_gt", "sd_gt"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_norm_arc <- loo(log_lik)
loo_norm_arc

loo_compare(loo_norm_arc, loo_neg)

post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))
mcmc_areas(post, pars = c("slope_gdp", "slope_nbi", "beta"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp", "slope_nbi"))



# Posterior predictive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))


hist(post$mean_p, breaks = 100)
abline(v = mean(nr_articles_data$nr_articles_arc), col = "red")

hist(post$sd_p, breaks = 100)
abline(v = sd(nr_articles_data$nr_articles_arc), col = "red")

plot(log(nr_articles_data$nr_articles_arc), log(post_mean_nr_articles_pred))
abline(a = 0, b = 1)


d.pred <- data.frame(
  country = nr_articles_data$gdp_country_name,
  nr_articles = nr_articles_data$nr_articles_arc,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = nr_articles)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = nr_articles_pred, label = country)) +
  geom_point()+
  geom_text()+
  geom_point(aes(y = nr_articles), col = "red", alpha = 0.4)


p_norm <- sapply(1:nrow(nr_articles_data), 
                 function(i){
                   mean(post_nr_articles_pred[,i] < nr_articles_data$article_per_capita_stan[i])
                 })

hist(p_norm)






# Neg Bin Income levels --------------------------------------------------------
stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  num_lvl = 4,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  income_lvl = nr_articles_data$income_lvl,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 3,
                  prior_sd_i = 3)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_12_gdp_nr_articles.stan")



fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta_0", "mean_gt", "sd_gt"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_neg_level <- loo(log_lik)
loo_neg_level

loo_compare(loo_neg_level, loo_neg)

post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp[1]", "slope_gdp[2]", "slope_gdp[3]", "slope_gdp[4]", "slope_nbi"))
mcmc_areas(post, pars = c("slope_gdp[1]", "slope_gdp[2]", "slope_gdp[3]", "slope_gdp[4]",  "slope_nbi", "beta_0"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp[1]", "slope_gdp[2]", "slope_gdp[3]", "slope_gdp[4]",  "slope_nbi"))

hist(post$mean_p)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p)
abline(v = sd(nr_articles_data$nr_articles), col = "red")


# Posterior predictive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))

plot(log(post_mean_nr_articles_pred), log(nr_articles_data$nr_articles))
abline(a = 0, b = 1)

d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = nr_articles)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()


p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i]) + 0.5*(mean(post_nr_articles_pred[,i]== nr_articles_data$nr_articles[i]))
                })

hist(p_mid)

p_norm <- sapply(1:nrow(nr_articles_data), 
                 function(i){
                   mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i])
                 })

hist(p_norm)

p_upper <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) <= nr_articles_data$nr_articles[i])
                   })
p_lower <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) < nr_articles_data$nr_articles[i])
                   })

p_interval <- data_frame(p_lower = p_lower,
                         p_upper = p_upper)
p_values <- data_frame(bins_low = seq(0, 0.9, by = 0.1),
                       bins_high = seq(0.1, 1, by = 0.1),
                       height = 0)


for(i in 1:nrow(p_interval)){
  
  for(h in 1:nrow(p_values)){
    overlap <- max(0, 
                   min(p_interval$p_upper[i], p_values$bins_high[h]) - 
                     max(p_interval$p_lower[i], p_values$bins_low[h]))
    prop <- overlap/0.1
    p_values$height[h] <- p_values$height[h] + prop
  }
}



plot(x = seq(0.05, 0.95, by = 0.1), p_values$height) 
barplot(p_values$height)




# Neg Bin Income levels ONLY --------------------------------------------------------
stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  num_lvl = 4,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  income_lvl = nr_articles_data$income_lvl,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 3,
                  prior_sd_i = 3)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_13_gdp_nr_articles.stan")



fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept_gdp", "beta_0", "mean_gt", "sd_gt"))

log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_neg_level_only <- loo(log_lik)
loo_neg_level_only

loo_compare(loo_neg_level_only, loo_neg)

post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp[1]", "slope_gdp[2]", "slope_gdp[3]", "slope_gdp[4]", "slope_nbi"))
mcmc_areas(post, pars = c("slope_gdp[1]", "slope_gdp[2]", "slope_gdp[3]", "slope_gdp[4]",  "slope_nbi", "beta_0"))
mcmc_pairs(post, pars = c("intercept", "slope_gdp[1]", "slope_gdp[2]", "slope_gdp[3]", "slope_gdp[4]",  "slope_nbi"))

hist(post$mean_p)
abline(v = mean(nr_articles_data$nr_articles), col = "red")

hist(post$sd_p)
abline(v = sd(nr_articles_data$nr_articles), col = "red")


# Posterior predictive p-value checks:
post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.055, 0.945))

plot(log(post_mean_nr_articles_pred), log(nr_articles_data$nr_articles))
abline(a = 0, b = 1)

d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_data_low = post_CI_nr_articles_pred[1, ],
  nr_articles_data_high = post_CI_nr_articles_pred[2, ]
)

ggplot(data = d.pred, aes(x = gdp, y = nr_articles)) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_data_low, ymax = nr_articles_data_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()


p_mid <- sapply(1:nrow(nr_articles_data), 
                function(i){
                  mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i]) + 0.5*(mean(post_nr_articles_pred[,i]== nr_articles_data$nr_articles[i]))
                })

hist(p_mid)

p_norm <- sapply(1:nrow(nr_articles_data), 
                 function(i){
                   mean(post_nr_articles_pred[,i] < nr_articles_data$nr_articles[i])
                 })

hist(p_norm)

p_upper <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) <= nr_articles_data$nr_articles[i])
                   })
p_lower <-  sapply(1:nrow(nr_articles_data), 
                   function(i){
                     mean(unlist(post_nr_articles_pred[,i]) < nr_articles_data$nr_articles[i])
                   })

p_interval <- data_frame(p_lower = p_lower,
                         p_upper = p_upper)
p_values <- data_frame(bins_low = seq(0, 0.9, by = 0.1),
                       bins_high = seq(0.1, 1, by = 0.1),
                       height = 0)


for(i in 1:nrow(p_interval)){
  
  for(h in 1:nrow(p_values)){
    overlap <- max(0, 
                   min(p_interval$p_upper[i], p_values$bins_high[h]) - 
                     max(p_interval$p_lower[i], p_values$bins_low[h]))
    prop <- overlap/0.1
    p_values$height[h] <- p_values$height[h] + prop
  }
}



plot(x = seq(0.05, 0.95, by = 0.1), p_values$height) 
barplot(p_values$height)






















# Prior sensitivity Analysis for best model ------------------------------------


# Same distributions
prior_sd <- c(1.5, 1, 5, 10)
prior_sd_sd <- c(1, 1, 1/2, 1/3)

prior_names <- c("Norm(0, 1.5)", "Norm(0, 1)", "Norm(0, 5)", "Norm(0, 10)")

post_values <- data.frame(prior = rep(prior_names, each = 8000),
                          slope_gdp = 0,
                          slope_nbi = 0)


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_01_gdp_nr_articles.stan")

start <- 1

for(i in 1:length(prior_sd)){
  stan_data <- list(N_a = nrow(nr_articles_data), 
                    Nr_articles = nr_articles_data$nr_articles,
                    GDP = nr_articles_data$gdp_stan,
                    NBI = nr_articles_data$nbi_stan,
                    pop_est = nr_articles_data$pop_est,
                    prior_mean_s = 0,
                    prior_mean_i = 0,
                    prior_sd_s = prior_sd[i],
                    prior_sd_i = prior_sd[i],
                    prior_sd_sd = prior_sd_sd[i])
  
  
  fit <- m$sample(
    data = stan_data,
    iter_warmup = 2000,
    iter_sampling = 2000,
    chains = 4,
    parallel_chains = 4)
  
  post_values$slope_gdp[start:(start+7999)] <- unlist(fit$draws(format = "df", variables = "slope_gdp")[1])
  post_values$slope_nbi[start:(start+7999)] <- unlist(fit$draws(format = "df", variables = "slope_nbi")[1])
  
  start <- start+8000
  
}

gdp_mean <- post_values |> 
  filter(prior == "Norm(0, 1.5)") |> 
  summarise(mean = mean(slope_gdp)) |> 
  as.numeric()

nbi_mean <- post_values |> 
  filter(prior == "Norm(0, 1.5)") |> 
  summarise(mean = mean(slope_nbi)) |> 
  as.numeric()

pdf("02_analysis/03_figures/prior_sensitivity_gdp_number_of_articles.pdf")

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_gdp, fill = prior)) +
  geom_vline(xintercept = gdp_mean, linetype = "dashed") + 
  xlab(expression(beta[1])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()

pdf("02_analysis/03_figures/prior_sensitivity_nbi_number_of_articles.pdf")

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_nbi, fill = prior)) +
  geom_vline(xintercept = nbi_mean, linetype = "dashed") + 
  xlab(expression(beta[2])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()

# Wider distributions
plot_list_2 <- list()
prior_sd <- c(1.5, 1, 5, 10)
prior_sd_sd <- c(1, 1, 10, 15)
m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_01_alt_gdp_nr_articles.stan")


for(i in 1:length(prior_sd)){
  stan_data <- list(N_a = nrow(nr_articles_data), 
                    Nr_articles = nr_articles_data$nr_articles,
                    GDP = nr_articles_data$gdp_stan,
                    NBI = nr_articles_data$nbi_stan,
                    prior_mean_s = 0,
                    prior_mean_i = 0,
                    prior_sd_s = prior_sd[i],
                    prior_sd_i = prior_sd[i],
                    prior_sd_sd = prior_sd_sd[i],
                    prior_mean_sd = 0)
  
  
  fit <- m$sample(
    data = stan_data,
    iter_warmup = 2000,
    iter_sampling = 2000,
    chains = 4,
    parallel_chains = 4)
  
  post_slope <- fit$draws(format = "df", variables = "slope_gdp")[1]
  
  plot_list_2[[i]] <- ggplot(data = post_slope, aes(x = slope_gdp)) +
    geom_histogram(color = "black", fill = "gray", binwidth = 0.05) + 
    xlab("slope GDP") + xlim(0, 3) +
    geom_vline(xintercept = mean(post_slope$slope_gdp), 
               linetype = "dashed", color = "maroon", size = 1) +
    theme_minimal()
}

pdf("02_analysis/03_figures/prior_sensitivity_gdp_number_of_articles.pdf")

grid.arrange(plot_list[[1]], plot_list[[2]], 
             plot_list[[3]], plot_list[[4]],
             plot_list_2[[1]], plot_list_2[[2]], 
             plot_list_2[[3]], plot_list_2[[4]], ncol = 4)

dev.off()



# Diagnostics plotting final model ------------------------


# Poisson

stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean = 0,
                  prior_sd = 1.5)



m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_gdp_nr_articles.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "mean_gt", "sd_gt"))


log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_pois <- loo(log_lik)
loo_pois

# Negative binomial

stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 1.5,
                  prior_sd_i = 1.5,
                  prior_sd_sd = 1,
                  prior_mean_sd = 0)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_01_gdp_nr_articles.stan")

fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "mean_gt", "sd_gt"))


log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_neg <- loo(log_lik)


# Comparison 


loo_compare(loo_neg, loo_pois)
comparison <- loo_compare(loo_neg_gdp_pop, loo_neg_pop, loo_neg, loo_neg_gdp, loo_neg_nbi_pop, loo_neg_nbi, loo_pois)

print(comparison, digits = 1, p_worse = TRUE, simplify = F)


# Posterior vs Prior check --------------------------------------------------------

stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 1.5,
                  prior_sd_i = 1.5,
                  prior_sd_sd = 1,
                  prior_mean_sd = 0)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_01_gdp_nr_articles.stan")



fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)

fit$summary(variables = c("intercept", "slope_gdp", "beta_0", "mean_gt", "sd_gt"))
fit$summary(variables = c("intercept", "slope_gdp", "beta_0", "mean_gt", "sd_gt"),
            quantiles = ~ quantile(., probs = c(0.05, 0.95)))

post <- fit$draws(format = "df")

pdf("02_analysis/03_figures/prior_posterior_b1_number_of_articles.pdf")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_gdp), color = "palevioletred") +
  xlab(expression(beta[1])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

pdf("02_analysis/03_figures/prior_posterior_b2_number_of_articles.pdf")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_nbi), color = "palevioletred") +
  xlab(expression(beta[2])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

summary_data <- data.frame(mean = post$mean_p,
                           sd = post$sd_p)
label <- data.frame(NULL)

pdf("02_analysis/03_figures/p_mean_number_of_articles.pdf")

ggplot(data = summary_data, aes(x= mean)) +
  geom_histogram(color="black", fill="grey", alpha = 0.8, bins = 50) +
  geom_text(data = label,  aes(x = 30, y = 3000, label = "Observed mean"), 
            color = "palevioletred", family = "serif") +
  geom_vline(xintercept = mean(nr_articles_data$nr_articles), 
             color = "palevioletred", linewidth = 0.8, linetype = "dashed") +
  xlab("Replicated mean") + ylab("Frequency") +
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

pdf("02_analysis/03_figures/p_sd_number_of_articles.pdf")

ggplot(data = summary_data, aes(x= sd)) +
  geom_histogram(color="black", fill="grey", alpha = 0.8, bins = 50) +
  geom_text(data = label,  aes(x = 250, y = 3700, label = "Observed sd"), 
            color = "palevioletred", family = "serif") +
  geom_vline(xintercept = sd(nr_articles_data$nr_articles), color = "palevioletred",
             linewidth = 0.8, linetype = "dashed") +
  xlab("Replicated sd") + ylab("Frequency") +
  theme_minimal() +
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

post_nr_articles_pred <- fit$draws(format = "df", variables = "nr_articles_predict")[1:nrow(nr_articles_data)]
post_mean_nr_articles_pred <- apply(post_nr_articles_pred, 2, mean)
post_CI_nr_articles_pred <- apply(post_nr_articles_pred, 2, quantile, probs = c(0.05, 0.95))

d.pred <- data.frame(
  nr_articles = nr_articles_data$nr_articles,
  gdp = nr_articles_data$gdp_stan,
  nbi = nr_articles_data$nbi_stan,
  nr_articles_pred = post_mean_nr_articles_pred,
  nr_articles_pred_low = post_CI_nr_articles_pred[1, ],
  nr_articles_pred_high = post_CI_nr_articles_pred[2, ],
  nr_articles_1 = unlist(post_nr_articles_pred[1,])
)

ggplot(data = d.pred, aes(x = gdp, y = nr_articles )) +
  geom_point() +
  geom_point(aes(y = nr_articles_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = nr_articles_pred_low, ymax =  nr_articles_pred_high),  
                 col = "blue", alpha = 0.2) +
  xlab("GDP(Standardised)") + ylab("Number of articles") +
  theme_minimal()

ggsave("02_analysis/03_figures/predicted_means_and_sd_nr_articles.pdf",
       width = 14, height = 10, units = "cm")



# Plotting final model ------------------------------------------


stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 1.5,
                  prior_sd_i = 1.5,
                  prior_sd_sd = 1,
                  prior_mean_sd = 0)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_01_gdp_nr_articles.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)

fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta_0", "mean_gt", "sd_gt"))
fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta_0", "mean_gt", "sd_gt"),
            quantiles = ~ quantile(., probs = c(0.05, 0.95)))

post <- fit$draws(format = "df")

range(nr_articles_data$gdp_stan)                       
post_gdp <- seq(-1, 3.7, length.out = 50)                 
post_lambda <- sapply(post_gdp, function(i) (exp(post$intercept + post$slope_gdp*i + post$slope_nbi*mean(nr_articles_data$nbi_stan))))
post_mean_lambda <- apply(post_lambda, 2, mean)
post_CI_lambda <- apply(post_lambda, 2, quantile, probs = c(0.05, 0.950))


mean <- mean(nr_articles_data$gdp)
sd <- sd(nr_articles_data$gdp)
range(nr_articles_data$gdp)  
d <- data.frame(post_gdp = post_gdp,
                post_mean_lambda = post_mean_lambda,
                post_mean_CI_low = post_CI_lambda[1, ],
                post_mean_CI_high = post_CI_lambda[2,])

pdf("02_analysis/03_figures/gdp_number_of_articles_neg_bin.pdf")

ggplot(data = d, aes(x = (sd*(post_gdp)+mean), y = post_mean_lambda)) +
  #geom_ribbon(aes(ymin= post_CI_nr_articles_low, ymax = post_CI_nr_articles_high),
  #            fill = "palevioletred", alpha = 0.2) #+ 
  #geom_point(data = nr_articles_data, aes(x = gdp_10, y = nr_articles/pop_est), pch = 16, col = "palevioletred") +
  geom_line(color = "palevioletred") +
  geom_rug(data = nr_articles_data, aes(x = gdp, y = nr_articles), sides = "b") +
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "palevioletred", alpha = 0.6) + 
  xlab("GDP per capita") + ylab("Number of Articles") +

  theme_minimal() +
  theme(text = element_text(size = 14, family = "serif")) 


dev.off()

range(nr_articles_data$nbi_stan)
mean <- mean(nr_articles_data$nbi)
sd <- sd(nr_articles_data$nbi)

post_nbi <- seq(-2.85, 2.85, length.out = 50)                 
post_lambda <- sapply(post_nbi, function(i) (exp(post$intercept + post$slope_gdp*mean(nr_articles_data$gdp_stan) + post$slope_nbi*i)))
post_mean_lambda <- apply(post_lambda, 2, mean)
post_CI_lambda <- apply(post_lambda, 2, quantile, probs = c(0.05, 0.950))




d <- data.frame(post_nbi = post_nbi,
                post_mean_lambda = post_mean_lambda,
                post_mean_CI_low = post_CI_lambda[1, ],
                post_mean_CI_high = post_CI_lambda[2,])

pdf("02_analysis/03_figures/nbi_number_of_articles_neg_bin.pdf")

ggplot(data = d, aes(x = (sd*(post_nbi)+mean), y = post_mean_lambda)) +
  #geom_ribbon(aes(ymin= post_CI_nr_articles_low, ymax = post_CI_nr_articles_high),
  #            fill = "palevioletred", alpha = 0.2) #+ 
  #geom_point(data = nr_articles_data, aes(x = gdp_10, y = nr_articles/pop_est), pch = 16, col = "palevioletred") +
  geom_line(color = "palevioletred") +
  geom_rug(data = nr_articles_data, aes(x = nbi, y = nr_articles), sides = "b") +
  ylim(c(0, 20))+
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "palevioletred", alpha = 0.6) + 
  xlab("Biodiversity score") + ylab("Number of Articles") +
  theme_minimal() +
  theme(text = element_text(size = 14, family = "serif"))


dev.off()



# Prediction final model ------------------------


# Neg_bin_gdp_nbi

stan_data <- list(N_a = nrow(nr_articles_data), 
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 1.5,
                  prior_sd_i = 1.5,
                  prior_sd_sd = 1,
                  prior_mean_sd = 0)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/03_01_gdp_nr_articles.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)

post <- fit$draws(format = "df")
fit$summary()


# Increase in 1 SD GDP

gdp_sd <- sd(nr_articles_data$gdp)
gdp_mean <- mean(nr_articles_data$gdp)

exp(mean(post$slope_gdp))
exp(mean(post$slope_gdp)* 2)


post_lambda_0 <- exp(post$intercept + post$slope_gdp*200 + post$slope_nbi *0)
post_lambda_1 <- exp(post$intercept + post$slope_gdp*201+ post$slope_nbi *0)

post_nr_articles_predict_0_sd <- rnbinom(n = 8000, mu = post_lambda_0, size = post$beta_0)
post_nr_articles_predict_1_sd <- rnbinom(n = 8000, mu = post_lambda_1, size = post$beta_0)

mean(post_nr_articles_predict_0_sd)
mean(post_nr_articles_predict_1_sd)
mean_increase_nr_articles_1_sd <- mean(post_nr_articles_predict_1_sd) / mean(post_nr_articles_predict_0_sd)

mean_diff_nr_articles_1_sd <- mean(post_nr_articles_predict_1_sd - post_nr_articles_predict_0_sd)
sd_diff_nr_articles_1_sd <- sd(post_nr_articles_predict_1_sd - post_nr_articles_predict_0_sd)

plot(density(post_nr_articles_predict_1_sd - post_nr_articles_predict_0_sd))
abline(v = 0)

ratio_higher <- c()
for(i in 1:100){
  post_nr_articles_predict_0_sd <- rnbinom(n = 8000, mu = post_lambda_0, size = post$beta_0)
  post_nr_articles_predict_1_sd <- rnbinom(n = 8000, mu = post_lambda_1, size = post$beta_0)
  ratio_higher[i] <- sum(((post_nr_articles_predict_1_sd - post_nr_articles_predict_0_sd)>0))/length(post_nr_articles_predict_1_sd)
}

mean(ratio_higher)
sd(ratio_higher)


# Increase in 1 SD NBI

nbi_sd <- sd(nr_articles_data$nbi)
nbi_mean <- mean(nr_articles_data$nbi)

exp(mean(post$slope_nbi))
exp(mean(post$slope_nbi)* 2)


post_lambda_0 <- exp(post$intercept + post$slope_gdp*0 + post$slope_nbi *200)
post_lambda_1 <- exp(post$intercept + post$slope_gdp*0+ post$slope_nbi *201)

post_nr_articles_predict_0_sd <- rnbinom(n = 8000, mu = post_lambda_0, size = post$beta_0)
post_nr_articles_predict_1_sd <- rnbinom(n = 8000, mu = post_lambda_1, size = post$beta_0)

mean(post_nr_articles_predict_0_sd)
mean(post_nr_articles_predict_1_sd)
mean_increase_nr_articles_1_sd <- mean(post_nr_articles_predict_1_sd) / mean(post_nr_articles_predict_0_sd)

mean_diff_nr_articles_1_sd <- mean(post_nr_articles_predict_1_sd - post_nr_articles_predict_0_sd)
sd_diff_nr_articles_1_sd <- sd(post_nr_articles_predict_1_sd - post_nr_articles_predict_0_sd)

plot(density(post_nr_articles_predict_1_sd - post_nr_articles_predict_0_sd))
abline(v = 0)

ratio_higher <- c()
for(i in 1:100){
  post_nr_articles_predict_0_sd <- rnbinom(n = 8000, mu = post_lambda_0, size = post$beta_0)
  post_nr_articles_predict_1_sd <- rnbinom(n = 8000, mu = post_lambda_1, size = post$beta_0)
  ratio_higher[i] <- sum(((post_nr_articles_predict_1_sd - post_nr_articles_predict_0_sd)>0))/length(post_nr_articles_predict_1_sd)
}

mean(ratio_higher)
sd(ratio_higher)






