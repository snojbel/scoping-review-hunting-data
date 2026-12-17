## ---------------------------
##
## Script name: GDP_length_of_data_set
##
## Purpose of script:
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


## Load Data ---------------------------


gdp_article_data <- read.csv("01_data/02_clean/03_article_data/country_offset.csv")

gdp_article_data <- gdp_article_data |> 
  mutate(pop_stan = (pop_est_mean-mean(pop_est_mean))/sd(pop_est_mean))



# Plotting prior -------------------------------------

prior_mean <-  0
prior_sd <-  1.5
prior_sd_sd <-  1

slope_gdp_p <- rnorm(8000, prior_mean, prior_sd)

d.prior <- data.frame(slope_gdp_p = slope_gdp_p)

ggplot(data = d.prior, aes(x = slope_gdp_p)) +
  geom_density()


# GDP --------------------------------------------------------------


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_01_gdp_length_data_set.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  prior_mean = 0,
                  prior_sd = 1.5,
                  prior_sd_sd = 1)


fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4
)



fit$summary(variables = c("intercept", "slope_gdp", "sigma", "mean_gt", "sd_gt"))

post <- fit$draws(format = "df")  #, variables = c("intercept", "slope", "sigma")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density()+
  geom_density(data = post, aes(x = slope_gdp, color = "palevioletred")) +
  xlab(paste0("\u03b2", "1")) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal()

ggsave("02_analysis/03_figures/prior_posterior_length_of_data.pdf",
                 width = 14, height = 10, units = "cm")


log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_gdp <- loo(log_lik)
loo_gdp

mcmc_areas(post, pars = c("intercept", "slope_gdp", "sigma"))
mcmc_trace(post, pars = c("intercept", "slope_gdp", "sigma"))

# Posterior predictive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  year = gdp_article_data$year,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

mean(post_mean_length_pred>gdp_article_data$mean_length)

ggplot(data = d.pred, aes(x = log(length), y = log(length_pred)))+
  geom_point() +
  geom_abline(slope = 1, intercept = 0, lty = "dashed") +
  annotate(geom="text", x=3.2, y=4.2, label="p = 0.72",
           color="black")+
  xlab("Actual length [log(years)]") + ylab("Predicted length [log(years)]") +
  ylim(c(0, 5)) +
  theme_minimal() 

ggsave("02_analysis/03_figures/predicted_actual_length_of_data.pdf",
       width = 14, height = 10, units = "cm")

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4)+
  theme_minimal()

p_values <- sapply(1:nrow(gdp_article_data), 
                function(i){
                  mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                })

mean(p_values)

p_data <- data.frame(p_values = p_values)

ggplot(data = p_data, aes(x= p_values)) +
  geom_histogram(color="black", fill="grey", breaks = seq(0,1,by=0.1)) +
  xlab("p values") + ylab("Frequency") +
  theme_minimal()

ggsave("02_analysis/03_figures/p_pointwise_length_of_data.pdf",
       width = 14, height = 10, units = "cm")


summary_data <- data.frame(mean = post$mean_p,
                           sd = post$sd_p)


ggplot(data = summary_data, aes(x= mean)) +
  geom_histogram(color="black", fill="grey") +
  geom_vline(xintercept = mean(gdp_article_data$mean_length), color = "palevioletred") +
  annotate(geom = "text", x = 13, y = 1200, label = "Sample mean", color = "palevioletred") +
  xlab("Mean of Predicted data") + ylab("Frequency") +
  theme_minimal()

ggsave("02_analysis/03_figures/p_mean_length_of_data.pdf",
       width = 14, height = 10, units = "cm")

ggplot(data = summary_data, aes(x= sd)) +
  geom_histogram(color="black", fill="grey") +
  geom_vline(xintercept = mean(gdp_article_data$mean_length), color = "palevioletred") +
  annotate(geom = "text", x = 40, y = 4000, label = "Sample sd", color = "palevioletred") +
  xlab("Standard deviation of Predicted data") + ylab("Frequency") +
  theme_minimal()


ggsave("02_analysis/03_figures/p_sd_length_of_data.pdf",
       width = 14, height = 10, units = "cm")

# Biodiversity --------------------------------------------------------------


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_01_gdp_length_data_set.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$nbi_stan,
                  prior_mean = 0,
                  prior_sd = 1.5,
                  prior_sd_sd = 1)


fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4
)



fit$summary(variables = c("intercept", "slope_gdp", "sigma", "mean_gt", "sd_gt"))

post <- fit$draws(format = "df")  #, variables = c("intercept", "slope", "sigma")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density()+
  geom_density(data = post, aes(x = slope_gdp, color = "palevioletred")) +
  xlab(paste0("\u03b2", "2")) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal()

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_nbi <- loo(log_lik)
loo_nbi

loo_compare(loo_nbi, loo_gdp)

mcmc_areas(post, pars = c("intercept", "slope_gdp", "sigma"))
mcmc_trace(post, pars = c("intercept", "slope_gdp", "sigma"))

# Posterior preditive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

mean(post_mean_length_pred>gdp_article_data$mean_length)

ggplot(data = d.pred, aes(x = log(length), y = log(length_pred)))+
  geom_point() +
  geom_abline(slope = 1, intercept = 0, lty = "dashed") +
  annotate(geom="text", x=3.2, y=4.2, label="p = 0.71",
           color="black")+
  xlab("Actual length [log(years)]") + ylab("Predicted length [log(years)]") +
  ylim(c(0, 5)) +
  theme_minimal() 


ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4)+
  theme_minimal()

p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

mean(p_values)

p_data <- data.frame(p_values = p_values)

ggplot(data = p_data, aes(x= p_values)) +
  geom_histogram(color="black", fill="grey", breaks = seq(0,1,by=0.1)) +
  xlab("p values") + ylab("Frequency") +
  theme_minimal()


summary_data <- data.frame(mean = post$mean_p,
                           sd = post$sd_p)


ggplot(data = summary_data, aes(x= mean)) +
  geom_histogram(color="black", fill="grey") +
  geom_vline(xintercept = mean(gdp_article_data$mean_length), color = "palevioletred") +
  annotate(geom = "text", x = 13, y = 1200, label = "Sample mean", color = "palevioletred") +
  xlab("Mean of Predicted data") + ylab("Frequency") +
  theme_minimal()

ggplot(data = summary_data, aes(x= sd)) +
  geom_histogram(color="black", fill="grey") +
  geom_vline(xintercept = mean(gdp_article_data$mean_length), color = "palevioletred") +
  annotate(geom = "text", x = 40, y = 4000, label = "Sample sd", color = "palevioletred") +
  xlab("Standard deviation of Predicted data") + ylab("Frequency") +
  theme_minimal()


# Year --------------------------------------------------------------


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_01_gdp_length_data_set.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$year-min(gdp_article_data$year)+1,
                  prior_mean = 0,
                  prior_sd = 1.5,
                  prior_sd_sd = 1)


fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4
)



fit$summary(variables = c("intercept", "slope_gdp", "sigma", "mean_gt", "sd_gt"))

post <- fit$draws(format = "df")  #, variables = c("intercept", "slope", "sigma")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density()+
  geom_density(data = post, aes(x = slope_gdp, color = "palevioletred")) +
  xlab(paste0("\u03b2", "2")) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal()

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_year <- loo(log_lik)
loo_year

loo_compare(loo_nbi, loo_gdp, loo_year)

mcmc_areas(post, pars = c("intercept", "slope_gdp", "sigma"))
mcmc_trace(post, pars = c("intercept", "slope_gdp", "sigma"))

# Posterior preditive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

mean(post_mean_length_pred>gdp_article_data$mean_length)

ggplot(data = d.pred, aes(x = log(length), y = log(length_pred)))+
  geom_point() +
  geom_abline(slope = 1, intercept = 0, lty = "dashed") +
  annotate(geom="text", x=3.2, y=4.2, label="p = 0.71",
           color="black")+
  xlab("Actual length [log(years)]") + ylab("Predicted length [log(years)]") +
  ylim(c(0, 5)) +
  theme_minimal() 


ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4)+
  theme_minimal()

p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

mean(p_values)

p_data <- data.frame(p_values = p_values)

ggplot(data = p_data, aes(x= p_values)) +
  geom_histogram(color="black", fill="grey", breaks = seq(0,1,by=0.1)) +
  xlab("p values") + ylab("Frequency") +
  theme_minimal()


summary_data <- data.frame(mean = post$mean_p,
                           sd = post$sd_p)


ggplot(data = summary_data, aes(x= mean)) +
  geom_histogram(color="black", fill="grey") +
  geom_vline(xintercept = mean(gdp_article_data$mean_length), color = "palevioletred") +
  annotate(geom = "text", x = 13, y = 1200, label = "Sample mean", color = "palevioletred") +
  xlab("Mean of Predicted data") + ylab("Frequency") +
  theme_minimal()

ggplot(data = summary_data, aes(x= sd)) +
  geom_histogram(color="black", fill="grey") +
  geom_vline(xintercept = mean(gdp_article_data$mean_length), color = "palevioletred") +
  annotate(geom = "text", x = 40, y = 4000, label = "Sample sd", color = "palevioletred") +
  xlab("Standard deviation of Predicted data") + ylab("Frequency") +
  theme_minimal()


# GDP + Biodiversity ------------------------------------------------------



m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_02_gdp_length_data_set.stan")


stan_data <- list(N_a = nrow(gdp_article_data),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  NBI = gdp_article_data$nbi_stan,
                  pop_est = gdp_article_data$pop_est_mean,
                  prior_mean = 0,
                  prior_sd = 1.5)

fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4
)



fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "sigma", "mean_gt", "sd_gt"))

# Posterior

post <- fit$draws(format = "df") #, variables = c("intercept", "slope", "slope_2", "sigma")

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_gdp_nbi <- loo(log_lik)
loo_gdp_nbi

loo_compare(loo_gdp, loo_gdp_nbi)

mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_nbi", "sigma"))
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi", "sigma"))



# Posterior predictive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4) +
  theme_minimal()


p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

hist(p_values)


# GDP + Year  ------------------------------------------------------------------



m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_02_gdp_length_data_set.stan")


stan_data <- list(N_a = nrow(gdp_article_data),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  NBI =  gdp_article_data$year-min(gdp_article_data$year)+1,
                  pop_est = gdp_article_data$pop_est_mean,
                  prior_mean = 0,
                  prior_sd = 5)

fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4
)



fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "sigma", "mean_gt", "sd_gt"))

# Posterior

post <- fit$draws(format = "df") #, variables = c("intercept", "slope", "slope_2", "sigma")

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_gdp_year <- loo(log_lik)
loo_gdp_year

loo_compare(loo_gdp, loo_gdp_nbi, loo_gdp_year)

mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_nbi", "sigma"))
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi", "sigma"))



# Posterior predictive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4) +
  theme_minimal()


p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

hist(p_values)


# GDP + Country offset -------------------------------------------------------


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_05_gdp_length_data_set.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  N_c = length(gdp_article_data[,c(23:99)]),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  pop_est = gdp_article_data$pop_stan,
                  num_countries = gdp_article_data$n_countries,
                  country_matrix = gdp_article_data[,c(23:99)],
                  prior_mean = 0,
                  prior_sd = 5,
                  prior_sd_sd = 1)


fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4,
  adapt_delta = 0.99
)

fit$summary(variables = c("intercept", "slope_gdp", "sigma", "mean_gt", "sd_gt", "country_mean", "country_sd"))


post <- fit$draws(format = "df")

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_gdp_country <- loo(log_lik)
loo_gdp_country 

loo_compare(loo_gdp, loo_gdp_country)

mcmc_areas(post, pars = c("intercept","slope_gdp", "sigma"))
mcmc_trace(post, pars = c("intercept","slope_gdp", "sigma"))


# Posterior predictive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4) +
  theme_minimal()


p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

hist(p_values)



# NBI + Country offset -------------------------------------------------------


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_05_gdp_length_data_set.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  N_c = length(gdp_article_data[,c(23:99)]),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$nbi_stan,
                  pop_est = gdp_article_data$pop_stan,
                  num_countries = gdp_article_data$n_countries,
                  country_matrix = gdp_article_data[,c(23:99)],
                  prior_mean = 0,
                  prior_sd = 5,
                  prior_sd_sd = 1)


fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4,
  adapt_delta = 0.99
)

fit$summary(variables = c("intercept", "slope_gdp", "sigma", "mean_gt", "sd_gt", "country_mean", "country_sd"))


post <- fit$draws(format = "df")

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_nbi_country <- loo(log_lik)
loo_nbi_country 

loo_compare(loo_gdp, loo_nbi_country)

mcmc_areas(post, pars = c("intercept","slope_gdp", "sigma"))
mcmc_trace(post, pars = c("intercept","slope_gdp", "sigma"))


# Posterior predictive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4) +
  theme_minimal()


p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

hist(p_values)

# GDP + Biodiversity + Country offset ------------------------------------------


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_03_gdp_length_data_set.stan")


stan_data <- list(N_a = nrow(gdp_article_data),
                  N_c = length(gdp_article_data[,c(23:99)]),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  NBI = gdp_article_data$nbi_stan,
                  pop_est = gdp_article_data$pop_est_mean,
                  num_countries = gdp_article_data$n_countries,
                  country_matrix = gdp_article_data[,c(23:99)],
                  prior_mean = 0,
                  prior_sd = 1.5,
                  prior_sd_sd = 1)



fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4,
  adapt_delta = 0.99
)

fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "sigma", "mean_gt", "sd_gt"))

fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "sigma", "mean_gt", "sd_gt"),
            quantiles = ~ quantile(., probs = c(0.05, 0.95)))

post <- fit$draws(format = "df")  

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density()+
  geom_density(data = post, aes(x = slope_gdp, color = "palevioletred")) +
  xlab(paste0("\u03b2", "1")) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal()

ggsave("02_analysis/03_figures/prior_posterior_b1_length_of_data.pdf",
       width = 14, height = 10, units = "cm")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density()+
  geom_density(data = post, aes(x = slope_nbi, color = "palevioletred")) +
  xlab(paste0("\u03b2", "2")) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal()

ggsave("02_analysis/03_figures/prior_posterior_b2_length_of_data.pdf",
       width = 14, height = 10, units = "cm")


log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_gdp_nbi_country <- loo(log_lik)
loo_gdp_nbi_country

loo_compare(loo_gdp, loo_gdp_nbi, loo_gdp_country, loo_gdp_nbi_country)
loo_compare(loo_gdp_nbi, loo_gdp_nbi_country)
loo_compare(loo_nbi, loo_gdp_nbi)
loo_compare(loo_gdp, loo_gdp_nbi)

mcmc_areas(post, pars = c("intercept","slope_gdp", "slope_nbi", "sigma"))
mcmc_trace(post, pars = c("intercept","slope_gdp", "slope_nbi", "sigma"))


# Posterior predictive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.05, 0.95))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  xlab("GDP(Standardised)") + ylab("Data length (Years)") +
  theme_minimal()

ggsave("02_analysis/03_figures/predicted_means_and_sd_length_of_data.pdf",
       width = 14, height = 10, units = "cm")

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4) +
  theme_minimal()


p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

hist(p_values)

p_data <- data.frame(p_values = p_values)

ggplot(data = p_data, aes(x= p_values)) +
  geom_histogram(color="black", fill="grey", breaks = seq(0,1,by=0.1)) +
  xlab("Posterior predictive p-values") + ylab("Frequency") +
  theme_minimal()

ggsave("02_analysis/03_figures/p_pointwise_length_of_data.pdf",
       width = 14, height = 10, units = "cm")


summary_data <- data.frame(mean = post$mean_p,
                           sd = post$sd_p)


ggplot(data = summary_data, aes(x= mean)) +
  geom_histogram(color="black", fill="grey") +
  geom_vline(xintercept = mean(gdp_article_data$mean_length), color = "palevioletred") +
  annotate(geom = "text", x = 13, y = 1200, label = "Sample mean", color = "palevioletred") +
  xlab("Mean of Predicted data") + ylab("Frequency") +
  theme_minimal()

ggsave("02_analysis/03_figures/p_mean_length_of_data.pdf",
       width = 14, height = 10, units = "cm")

ggplot(data = summary_data, aes(x= sd)) +
  geom_histogram(color="black", fill="grey") +
  geom_vline(xintercept = sd(gdp_article_data$mean_length), color = "palevioletred") +
  annotate(geom = "text", x = 40, y = 4000, label = "Sample sd", color = "palevioletred") +
  xlab("Standard deviation of Predicted data") + ylab("Frequency") +
  theme_minimal()


ggsave("02_analysis/03_figures/p_sd_length_of_data.pdf",
       width = 14, height = 10, units = "cm")




# GDP + Biodiversity + Country offset + Year -----------------------------------


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_04_gdp_length_data_set.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  N_c = length(gdp_article_data[,c(23:99)]),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  NBI = gdp_article_data$nbi_stan,
                  year = gdp_article_data$year-min(gdp_article_data$year)+1,
                  pop_est = gdp_article_data$pop_est_mean,
                  num_countries = gdp_article_data$n_countries,
                  country_matrix = gdp_article_data[,c(23:99)],
                  prior_mean = 0,
                  prior_sd = 1.5,
                  prior_sd_sd = 1)



fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4,
  adapt_delta = 0.99
)

fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi","slope_year", "sigma", "mean_gt", "sd_gt"))

cor(gdp_article_data$year-min(gdp_article_data$year)+1, gdp_article_data$gdp_stan)
cor(gdp_article_data$year-min(gdp_article_data$year)+1, gdp_article_data$nbi_stan)


# Year not correlated!

post <- fit$draws(format = "df")

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_gdp_nbi_country_year <- loo(log_lik)
loo_gdp_nbi_country_year 

loo_compare(loo_gdp, loo_gdp_nbi, loo_gdp_nbi_country, loo_gdp_nbi_country_year)

mcmc_areas(post, pars = c("intercept","slope_gdp", "slope_nbi", "slope_year", "sigma"))
mcmc_areas(post, pars = c("slope_gdp", "slope_year", "slope_nbi", "sigma"))

mcmc_trace(post, pars = c("intercept","slope_gdp", "slope_nbi","slope_year", "sigma"))



# Posterior predictive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4) +
  theme_minimal()


p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

hist(p_values)

loo_compare(loo_gdp, loo_nbi, loo_year, 
            loo_gdp_nbi, loo_gdp_country, loo_gdp_year, 
            loo_nbi_country, loo_gdp_nbi_country, loo_gdp_nbi_country_year)

loo_compare(loo_gdp, loo_gdp_nbi)
loo_compare(loo_gdp, loo_gdp_country)
loo_compare(loo_gdp, loo_gdp_year)
loo_compare(loo_gdp, loo_gdp_nbi_country)
loo_compare(loo_gdp, loo_gdp_nbi_country_year)

# GDP + Population ------------------------------------------------------



m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_06_gdp_length_data_set.stan")


stan_data <- list(N_a = nrow(gdp_article_data),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  pop_est = gdp_article_data$pop_stan,
                  prior_mean = 0,
                  prior_sd = 5)

fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4
)



fit$summary(variables = c("intercept", "slope_gdp", "slope_pop", "sigma", "mean_gt", "sd_gt"))

# Posterior

post <- fit$draws(format = "df") #, variables = c("intercept", "slope", "slope_2", "sigma")

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_gdp_pop <- loo(log_lik)
loo_gdp_pop

loo_compare(loo_gdp, loo_gdp_country, loo_gdp_nbi, loo_gdp_pop)
loo_compare(loo_gdp, loo_gdp_pop)


mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_pop", "sigma"))
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_pop", "sigma"))



# Posterior predictive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4) +
  theme_minimal()


p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

hist(p_values)













# GDP + Pop + Country offset -------------------------------------------------------


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_07_gdp_length_data_set.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  N_c = length(gdp_article_data[,c(23:99)]),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  pop_est = gdp_article_data$pop_stan,
                  num_countries = gdp_article_data$n_countries,
                  country_matrix = gdp_article_data[,c(23:99)],
                  prior_mean = 0,
                  prior_sd = 5,
                  prior_sd_sd = 1)


fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4,
  adapt_delta = 0.99
)

fit$summary(variables = c("intercept", "slope_gdp", "slope_pop", "sigma", "mean_gt", "sd_gt", "country_mean", "country_sd"))


post <- fit$draws(format = "df")

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_gdp_pop_country <- loo(log_lik)
loo_gdp_pop_country 

loo_compare(loo_gdp, loo_gdp_country, loo_gdp_pop_country  )

mcmc_areas(post, pars = c("intercept","slope_gdp", "slope_pop", "sigma"))
mcmc_trace(post, pars = c("intercept","slope_gdp", "sigma"))



# Neg Bin GDP ------------------------------------------------------



m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_gdp_length_data_set.stan")

gdp_article_data$mean_length[gdp_article_data$mean_length == 0.5] <- 0

stan_data <- list(N_a = nrow(gdp_article_data),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  prior_mean = 0,
                  prior_sd = 5)

fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4
)



fit$summary(variables = c("intercept", "slope_gdp", "sigma", "mean_gt", "sd_gt"))

# Posterior

post <- fit$draws(format = "df") #, variables = c("intercept", "slope", "slope_2", "sigma")

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_gdp_neg <- loo(log_lik)
loo_gdp_neg

loo_compare(loo_gdp, loo_gdp_neg)

mcmc_areas(post, pars = c("intercept", "slope_gdp", "sigma"))
mcmc_trace(post, pars = c("intercept", "slope_gdp", "sigma"))



# Posterior predictive p-value checks:
post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4) +
  theme_minimal()


p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

hist(p_values)








# PIT checks ------------------------------------------------------------------

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_04_gdp_length_data_set.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  N_c = length(gdp_article_data[,c(23:99)]),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  NBI = gdp_article_data$nbi_stan,
                  year = gdp_article_data$year-min(gdp_article_data$year)+1,
                  pop_est = gdp_article_data$pop_est_mean,
                  num_countries = gdp_article_data$n_countries,
                  country_matrix = gdp_article_data[,c(23:99)],
                  prior_mean = 0,
                  prior_sd = 1.5,
                  prior_sd_sd = 1)
fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4,
  adapt_delta = 0.99
)

post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.055, 0.945))

d.pred <- data.frame(
  length = gdp_article_data$mean_length,
  gdp = gdp_article_data$gdp_stan,
  nbi = gdp_article_data$nbi_stan,
  year = gdp_article_data$year,
  length_pred = post_mean_length_pred,
  length_pred_low = post_CI_length_pred[1, ],
  length_pred_high = post_CI_length_pred[2, ],
  length_1 = unlist(post_length_pred[1,])
)

mean(post_mean_length_pred>gdp_article_data$mean_length)

ggplot(data = d.pred, aes(x = log(length), y = log(length_pred)))+
  geom_point() +
  geom_abline(slope = 1, intercept = 0, lty = "dashed") +
  annotate(geom="text", x=3.2, y=4.2, label="p = 0.72",
           color="black")+
  xlab("Actual length [log(years)]") + ylab("Predicted length [log(years)]") +
  ylim(c(0, 5)) +
  theme_minimal() 

ggsave("02_analysis/03_figures/predicted_actual_length_of_data.pdf",
       width = 14, height = 10, units = "cm")

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_pred), col = "blue", alpha = 0.4)+
  geom_linerange(aes(ymin = length_pred_low, ymax =  length_pred_high),  
                 col = "blue", alpha = 0.2) +
  theme_minimal()

ggplot(data = d.pred, aes(x = gdp, y = length)) +
  geom_point() +
  geom_point(aes(y = length_1), col = "blue", alpha = 0.4)+
  theme_minimal()

p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

mean(p_values)

p_data <- data.frame(p_values = p_values)

pdf("02_analysis/03_figures/p_pointwise_length_of_data.pdf")

ggplot(data = p_data, aes(x= p_values)) +
  geom_histogram(color="black", fill="grey", breaks = seq(0,1,by=0.1)) +
  geom_hline(yintercept = nrow(p_data)/10,  linetype = "dashed", color = "palevioletred") +
  xlab("Randomised PIT p-values") + ylab("Frequency") +
  theme_minimal()

dev.off()



# Prior vs Posterior final model -----------------------------------------

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_04_gdp_length_data_set.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  N_c = length(gdp_article_data[,c(23:99)]),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  NBI = gdp_article_data$nbi_stan,
                  year = gdp_article_data$year-min(gdp_article_data$year)+1,
                  pop_est = gdp_article_data$pop_est_mean,
                  num_countries = gdp_article_data$n_countries,
                  country_matrix = gdp_article_data[,c(23:99)],
                  prior_mean = 0,
                  prior_sd = 1.5,
                  prior_sd_sd = 1)
fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4,
  adapt_delta = 0.99
)

post <- fit$draws(format = "df")  #, variables = c("intercept", "slope", "sigma")

pdf("02_analysis/03_figures/prior_posterior_gdp_length_of_data.pdf")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_gdp), color = "palevioletred") +
  xlab(expression(beta[1])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

pdf("02_analysis/03_figures/prior_posterior_nbi_length_of_data.pdf")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_nbi), color = "palevioletred") +
  xlab(expression(beta[2])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()


pdf("02_analysis/03_figures/prior_posterior_country_length_of_data.pdf")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = country_mean), color = "palevioletred") +
  xlab("z-country") + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()


# Prior Sensitivity for best model ---------------------------------------------



# Same distributions
prior_sd <- c(1.5, 1, 5, 10)
prior_sd_sd <- c(1, 1, 1/2, 1/3)

prior_names <- c("Norm(0, 1.5)", "Norm(0, 1)", "Norm(0, 5)", "Norm(0, 10)")

post_values <- data.frame(prior = rep(prior_names, each = 8000),
                          slope_gdp = 0,
                          slope_nbi = 0)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_04_gdp_length_data_set.stan")

start <- 1
for(i in 1:length(prior_sd)){
  stan_data <- list(N_a = nrow(gdp_article_data),
                    N_c = length(gdp_article_data[,c(23:99)]),
                    length_data = gdp_article_data$mean_length,
                    GDP = gdp_article_data$gdp_stan,
                    NBI = gdp_article_data$nbi_stan,
                    year = gdp_article_data$year-min(gdp_article_data$year)+1,
                    pop_est = gdp_article_data$pop_est_mean,
                    num_countries = gdp_article_data$n_countries,
                    country_matrix = gdp_article_data[,c(23:99)],
                    prior_mean = 0,
                    prior_sd = prior_sd[i],
                    prior_sd_sd = prior_sd_sd[i])
  
  
  fit <- m$sample(
    data = stan_data,
    iter_warmup = 2000,
    iter_sampling = 2000,
    chains = 4,
    parallel_chains = 4,
    adapt_delta = 0.99)
  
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

pdf("02_analysis/03_figures/prior_sensitivity_gdp_length.pdf")

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_gdp, fill = prior)) +
  geom_vline(xintercept = gdp_mean, linetype = "dashed") + 
  xlab(expression(beta[1])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()


pdf("02_analysis/03_figures/prior_sensitivity_nbi_length.pdf")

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
plot_list_2_gdp <- list()
plot_list_2_nbi <- list()
prior_sd <- c(1.5, 1, 5, 10)
prior_sd_sd <- c(1, 1, 10, 15)
m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_03_alt_gdp_length_data_set.stan")

for(i in 1:length(prior_sd)){
  stan_data <- list(N_a = nrow(gdp_article_data),
                    N_c = length(gdp_article_data[,c(23:99)]),
                    length_data = gdp_article_data$mean_length+0.1,
                    GDP = gdp_article_data$gdp_stan,
                    NBI = gdp_article_data$nbi_stan,
                    pop_est = gdp_article_data$pop_est_mean,
                    num_countries = gdp_article_data$n_countries,
                    country_matrix = gdp_article_data[,c(23:99)],
                    prior_mean = 0,
                    prior_sd = prior_sd[i], 
                    prior_sd_sd = prior_sd_sd[i])
  
  
  fit <- m$sample(
    data = stan_data,
    iter_warmup = 2000,
    iter_sampling = 2000,
    chains = 4,
    parallel_chains = 4)
  
  post_slope_gdp <- fit$draws(format = "df", variables = "slope_gdp")[1]
  post_slope_nbi <- fit$draws(format = "df", variables = "slope_nbi")[1]
  
  plot_list_2_gdp[[i]] <- ggplot(data = post_slope_gdp, aes(x = slope_gdp)) +
    geom_histogram(color = "black", fill = "gray", binwidth = 0.05) + 
    xlab("slope GDP") + xlim(-1, 1) +
    geom_vline(xintercept = mean(post_slope_gdp$slope_gdp), 
               linetype = "dashed", color = "maroon", linewidth = 1) +
    theme_minimal()
  
  plot_list_2_nbi[[i]] <- ggplot(data = post_slope_nbi, aes(x = slope_nbi)) +
    geom_histogram(color = "black", fill = "gray", binwidth = 0.05) + 
    xlab("slope Biodiveristy") + xlim(-1, 1) +
    geom_vline(xintercept = mean(post_slope_nbi$slope_nbi), 
               linetype = "dashed", color = "maroon", linewidth = 1) +
    theme_minimal()
}

pdf("02_analysis/03_figures/prior_sensitivity_wide_gdp_length.pdf")


grid.arrange(plot_list_gdp[[1]], plot_list_gdp[[2]], 
             plot_list_gdp[[3]], plot_list_gdp[[4]],
             plot_list_2_gdp[[1]], plot_list_2_gdp[[2]], 
             plot_list_2_gdp[[3]], plot_list_2_gdp[[4]], ncol = 4)

pdf("02_analysis/03_figures/prior_sensitivity_wide_nbi_length.pdf")
grid.arrange(plot_list_nbi[[1]], plot_list_nbi[[2]], 
             plot_list_nbi[[3]], plot_list_nbi[[4]],
             plot_list_2_nbi[[1]], plot_list_2_nbi[[2]], 
             plot_list_2_nbi[[3]], plot_list_2_nbi[[4]], ncol = 4)

dev.off()

# Plotting ---------------------------------------------------------------



m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_04_gdp_length_data_set.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  N_c = length(gdp_article_data[,c(23:99)]),
                  length_data = gdp_article_data$mean_length,
                  GDP = gdp_article_data$gdp_stan,
                  NBI = gdp_article_data$nbi_stan,
                  year = gdp_article_data$year-min(gdp_article_data$year)+1,
                  pop_est = gdp_article_data$pop_est_mean,
                  num_countries = gdp_article_data$n_countries,
                  country_matrix = gdp_article_data[,c(23:99)],
                  prior_mean = 0,
                  prior_sd = 1.5,
                  prior_sd_sd = 1)



fit <- m$sample(
  data = stan_data, 
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4,
  adapt_delta = 0.99
)

fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi","slope_year", "sigma", "mean_gt", "sd_gt"))

cor(gdp_article_data$year-min(gdp_article_data$year)+1, gdp_article_data$gdp_stan)
cor(gdp_article_data$year-min(gdp_article_data$year)+1, gdp_article_data$nbi_stan)


# Year not correlated!

post <- fit$draws(format = "df")

log_lik <- fit$draws(format = "array", variables = "log_lik")

loo_gdp_nbi_country_year <- loo(log_lik)
loo_gdp_nbi_country_year 

loo_compare(loo_gdp, loo_gdp_nbi, loo_gdp_nbi_country, loo_gdp_nbi_country_year)

mcmc_areas(post, pars = c("intercept","slope_gdp", "slope_nbi", "slope_year", "sigma"))
mcmc_areas(post, pars = c("slope_gdp", "slope_year", "sigma"))

mcmc_trace(post, pars = c("intercept","slope_gdp", "slope_nbi","slope_year", "sigma"))


fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "slope_year", "sigma", "mean_gt", "sd_gt", "country_sd"))
fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "slope_year", "sigma", "mean_gt", "sd_gt", "country_sd"),
            quantiles = ~ quantile(., probs = c(0.05, 0.95)))

post <- fit$draws(format = "df")

country_offset_mean <- mean(unlist(fit$summary(variables = "intercept_country_mean")[,2]))

## Prediction

## Increase in 1 SD

gdp_mean <- mean(gdp_article_data$avg_gdp)
gdp_sd <- sd(gdp_article_data$avg_gdp)

nbi_mean <- mean(gdp_article_data$avg_bio)
nbi_sd <- sd(gdp_article_data$avg_bio)

## GDP

exp(mean(post$slope_gdp))

post_lambda_0 <- (post$intercept + 
                  post$slope_gdp*0 + 
                  post$slope_nbi*mean(gdp_article_data$nbi_stan) + 
                  post$slope_year*mean(gdp_article_data$year-min(gdp_article_data$year)+1) + 
                  country_offset_mean)
post_lambda_1 <- (post$intercept + 
                  post$slope_gdp*1 + 
                    post$slope_nbi*mean(gdp_article_data$nbi_stan) + 
                    post$slope_year*mean(gdp_article_data$year-min(gdp_article_data$year)+1) +
                    country_offset_mean)

post_length_predict_0_sd <- rlnorm(n = 8000, meanlog = post_lambda_0, sdlog = post$sigma)
post_length_predict_1_sd <- rlnorm(n = 8000, meanlog = post_lambda_1, sdlog = post$sigma)

mean(post_length_predict_0_sd)
mean(post_length_predict_1_sd)
mean_increase_length_1_sd <- mean(post_length_predict_1_sd) / mean(post_length_predict_0_sd)

mean_diff_length_1_sd <- mean(post_length_predict_1_sd - post_length_predict_0_sd)
sd_diff_length_1_sd <- sd(post_length_predict_1_sd - post_length_predict_0_sd)

plot(density(post_length_predict_1_sd - post_length_predict_0_sd))
abline(v = 0)

ratio_higher <- c()
for(i in 1:100){
  post_length_predict_0_sd <- rlnorm(n = 8000, meanlog = post_lambda_0, sdlog = post$sigma)
  post_length_predict_1_sd <- rlnorm(n = 8000, meanlog = post_lambda_1, sdlog = post$sigma)
  ratio_higher[i] <- sum(((post_length_predict_1_sd - post_length_predict_0_sd)>0))/length(post_length_predict_1_sd)
}

mean(ratio_higher)
sd(ratio_higher)

## NBI

exp(mean(post$slope_nbi))

post_lambda_0 <- (post$intercept + 
                    post$slope_gdp*mean(gdp_article_data$gdp_stan)  + 
                    post$slope_nbi*0+ 
                    post$slope_year*mean(gdp_article_data$year-min(gdp_article_data$year)+1) + 
                    country_offset_mean)
post_lambda_1 <- (post$intercept + 
                    post$slope_gdp*mean(gdp_article_data$gdp_stan) + 
                    post$slope_nbi*1 + 
                    post$slope_year*mean(gdp_article_data$year-min(gdp_article_data$year)+1) +
                    country_offset_mean)
post_length_predict_0_sd <- rlnorm(n = 8000, meanlog = post_lambda_0, sdlog = post$sigma)
post_length_predict_1_sd <- rlnorm(n = 8000, meanlog = post_lambda_1, sdlog = post$sigma)

mean(post_length_predict_0_sd)
mean(post_length_predict_1_sd)
mean_increase_length_1_sd <- mean(post_length_predict_1_sd) / mean(post_length_predict_0_sd)

mean_diff_length_1_sd <- mean(post_length_predict_1_sd - post_length_predict_0_sd)
sd_diff_length_1_sd <- sd(post_length_predict_1_sd - post_length_predict_0_sd)

plot(density(post_length_predict_1_sd - post_length_predict_0_sd))
abline(v = 0)

ratio_smaller <- c()
for(i in 1:100){
  post_length_predict_0_sd <- rlnorm(n = 8000, meanlog = post_lambda_0, sdlog = post$sigma)
  post_length_predict_1_sd <- rlnorm(n = 8000, meanlog = post_lambda_1, sdlog = post$sigma)
  ratio_smaller[i] <- sum(((post_length_predict_1_sd - post_length_predict_0_sd)<0))/length(post_length_predict_1_sd)
}

mean(ratio_smaller)
sd(ratio_smaller)



## Plotting


range(gdp_article_data$gdp_stan)
post_gdp <- seq(-2.51, 2.1, length.out = 50)
post_mu <- sapply(post_gdp, function(i) exp(post$intercept + 
                                            post$slope_gdp*i + 
                                            post$slope_nbi*mean(gdp_article_data$nbi_stan) + 
                                            post$slope_year*mean(gdp_article_data$year-min(gdp_article_data$year)+1) +
                                            country_offset_mean))
post_mean_mu <- apply(post_mu, 2, mean)
post_CI_mu <- apply(post_mu, 2, quantile, probs = c(0.055, 0.945))

post_length_data <-  fit$draws(format = "df", variables = c("length_pred"))[c(1:nrow(gdp_article_data))]
post_mean_length_data <- apply(post_length_data, 2, mean)
post_CI_length_data <- apply(post_length_data, 2, quantile, probs = c(0.055, 0.945))


plot(gdp_article_data$gdp_stan, gdp_article_data$mean_length)
points(stan_data$GDP, post_mean_length_data, col = "pink")

cols <- rainbow(10)
plot(gdp_article_data$gdp_stan, gdp_article_data$mean_length, ylim = c(0, 400))
for(i in 1:10){
  points(stan_data$GDP, post_length_data[i,], col = cols[i])
}

par(mfrow = c(3, 3))
hist(gdp_article_data$mean_length, col = "green", xlim = c(0, 1500), breaks = seq(0, 1500, by = 10))
for(i in 1:8) hist(as.numeric(post_length_data[i,]), xlim = c(0, 1500), breaks = seq(0, 1500, by = 10))

par(mfrow = c(1, 1))

d <- data.frame(post_gdp = post_gdp,
                post_mean_mu = post_mean_mu,
                post_mean_CI_low = post_CI_mu[1, ],
                post_mean_CI_high = post_CI_mu[2,])

mean <- mean(gdp_article_data$avg_gdp)
sd <- sd(gdp_article_data$avg_gdp)
          

pdf("02_analysis/03_figures/length_of_data_set_gdp.pdf")

ggplot(data = d, aes(x = sd*post_gdp+mean, y = post_mean_mu))+
  geom_line(color = "palevioletred") +
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "palevioletred", alpha = 0.6) + 
  geom_rug(data = gdp_article_data, aes(x = avg_gdp, y = mean_length), sides = "b") +
  ylim(c(0, 20)) +
  xlab("GDP per capita") + ylab("Dataset length (Years)") +
  theme_minimal() +
  theme(text = element_text(size = 14, family = "serif"))


dev.off()

d2 <- data.frame(gdp = gdp_article_data$gdp_stan,
                 mean_length = gdp_article_data$mean_length,
                 post_mean_length_data = post_mean_length_data,
                 post_CI_length_data_low = post_CI_length_data[1,],
                 post_CI_length_data_high = post_CI_length_data[2,])

ggplot(data = d2, aes(x = gdp, y = post_mean_length_data))+
  geom_ribbon(aes(y = post_mean_length_data, ymin= post_CI_length_data_low, ymax = post_CI_length_data_high),
              fill = "palevioletred", alpha = 0.2) + 
  #geom_point(aes(y = mean_length), pch = 16, col = "palevioletred") +
  geom_line(color = "palevioletred") +
  #geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
  #            fill = "palevioletred", alpha = 0.6) + 
  xlab("GDP (Standardized)") + ylab("Dataset length (Years)") +
  theme_minimal()


range(gdp_article_data$nbi_stan)
post_nbi <- seq(-3.1, 2.5, length.out = 50)
post_mu <- sapply(post_nbi, function(i) exp(post$intercept + 
                                            post$slope_gdp*mean(gdp_article_data$gdp_stan) + 
                                            post$slope_nbi*i + 
                                            post$slope_year*mean(gdp_article_data$year-min(gdp_article_data$year)+1) +
                                            country_offset_mean))
post_mean_mu <- apply(post_mu, 2, mean)
post_CI_mu <- apply(post_mu, 2, quantile, probs = c(0.055, 0.945))

mean <- mean(gdp_article_data$avg_bio)
sd <- sd(gdp_article_data$avg_bio)
d <- data.frame(post_nbi = post_nbi,
                post_mean_mu = post_mean_mu,
                post_mean_CI_low = post_CI_mu[1, ],
                post_mean_CI_high = post_CI_mu[2,])

pdf("02_analysis/03_figures/length_of_data_set_nbi.pdf")

ggplot(data = d, aes(x = sd*post_nbi+mean, y = post_mean_mu))+
  geom_line(color = "palevioletred") +
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "palevioletred", alpha = 0.6) + 
  geom_rug(data = gdp_article_data, aes(x = avg_bio, y = mean_length), sides = "b") +
  ylim(c(0, 30)) +
  xlab("Biodiversity Score") + ylab("Dataset length (Years)") +
  theme_minimal() +
  theme(text =element_text(size = 14, family = "serif"))


dev.off()


