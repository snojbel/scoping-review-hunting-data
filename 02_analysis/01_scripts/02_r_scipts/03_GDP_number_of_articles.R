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

## Load data ---------------------------


nr_articles_data <- read.csv("01_data/02_clean/01_article_data/territory_summed_data.csv")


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



# Binomial ----------------------------------------------------------------------

stan_data <- list(N_a = nrow(nr_articles_data), 
                  N = 479,                      # the number of articles included in the summed data set
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean = 0,
                  prior_sd = 1.5)



m <- cmdstan_model(stan_file = "02_analysis/01_scripts/01_stan_models/03_gdp_nr_articles.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


# Visual diagnostics, R-hat and Pareto-K-----------------------------------------------

# Chains and estimates 
post <- fit$draws()
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))

# R-hat and effective sample size (ESS)
fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi"))[c(1, 8:10)]

# Pareto K
log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_binom <- loo(log_lik)
loo_binom



# Beta binomial ----------------------------------------------------------


stan_data <- list(N_a = nrow(nr_articles_data), 
                  N = 479,
                  Nr_articles = nr_articles_data$nr_articles,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  pop_est = nr_articles_data$pop_est,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 1.5,
                  prior_sd_i = 1.5,
                  prior_sd_sd = 1)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/01_stan_models/03_01_gdp_nr_articles.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)

post <- fit$draws(format = "df")

# Visual diagnostics, R-hat and Pareto-K-----------------------------------------------

# Visual differentiation of chains
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))

# R-hat and effective sample size (ESS)
fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta"))[c(1, 8:10)]

# Pareto-K
log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_beta <- loo(log_lik)
loo_beta

# Pareto Smoothed Importance Sampling Leave-One-Out Cross-Validation of Poisson and Negative-binomial ------

loo_compare(loo_binom, loo_beta)


# Results ----------------------------------------------------------------------

# Means:
means <- fit$summary(variables = c("slope_gdp", "slope_nbi"))[,1:2]
odds_ratio <- 1/(1+exp(-means[2]))/(1-(1/(1+exp(-means[2]))))

# 90% credible intervals:
cred <- fit$summary(variables = c("slope_gdp", "slope_nbi"),
            quantiles = ~ quantile(., probs = c(0.05, 0.95)))
odds_ratio_cred <- 1/(1+exp(-cred[2:3]))/(1-(1/(1+exp(-cred[2:3]))))


# Compare prior to posterior ---------------------------------------------------


pdf("02_analysis/02_figures/prior_posterior_b1_number_of_articles.pdf")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_gdp), color = "palevioletred") +
  xlab(expression(beta[1])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

pdf("02_analysis/02_figures/prior_posterior_b2_number_of_articles.pdf")

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_nbi), color = "palevioletred") +
  xlab(expression(beta[2])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

# Posterior predictive p-values (PPP) of mean and standard deviation -----------


summary_data <- data.frame(mean = post$mean_p,
                           sd = post$sd_p)
label <- data.frame(NULL)

pdf("02_analysis/02_figures/p_mean_number_of_articles.pdf")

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

pdf("02_analysis/02_figures/p_sd_number_of_articles.pdf")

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


# Comparison of prediction to data ---------------------------------------------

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


# Prior sensitivity checks ------------------------------------------------------

prior_sd <- c(1.5, 1, 5, 10)
prior_sd_sd <- c(1, 1, 1/2, 1/3)

prior_names <- c("Norm(0, 1.5)", "Norm(0, 1)", "Norm(0, 5)", "Norm(0, 10)")

post_values <- data.frame(prior = rep(prior_names, each = 8000),
                          slope_gdp = 0,
                          slope_nbi = 0)


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/01_stan_models/03_01_gdp_nr_articles.stan")

start <- 1

for(i in 1:length(prior_sd)){
  stan_data <- list(N_a = nrow(nr_articles_data), 
                    N = 479,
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

pdf("02_analysis/02_figures/prior_sensitivity_gdp_number_of_articles.pdf")

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_gdp, fill = prior)) +
  geom_vline(xintercept = gdp_mean, linetype = "dashed") + 
  xlab(expression(beta[1])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()

pdf("02_analysis/02_figures/prior_sensitivity_nbi_number_of_articles.pdf")

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_nbi, fill = prior)) +
  geom_vline(xintercept = nbi_mean, linetype = "dashed") + 
  xlab(expression(beta[2])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()



# Plotting results -------------------------------------------------------------


stan_data <- list(N_a = nrow(nr_articles_data), 
                  N = 479,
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

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/01_stan_models/03_01_gdp_nr_articles.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


post <- fit$draws(format = "df")

range(nr_articles_data$gdp_stan)                    # To determine range for which we want to predict over                      
post_gdp <- seq(-1, 3.8, length.out = 50)                 
post_lambda <- sapply(post_gdp, function(i) (1/(1 + exp(-(post$intercept + post$slope_gdp*i + post$slope_nbi*mean(nr_articles_data$nbi_stan))))))
post_mean_lambda <- apply(post_lambda*479, 2, mean)
post_CI_lambda <- apply(post_lambda*479, 2, quantile, probs = c(0.05, 0.950))


mean <- mean(nr_articles_data$gdp)
sd <- sd(nr_articles_data$gdp)
range(nr_articles_data$gdp)  
d <- data.frame(post_gdp = post_gdp,
                post_mean_lambda = post_mean_lambda,
                post_mean_CI_low = post_CI_lambda[1, ],
                post_mean_CI_high = post_CI_lambda[2,])

pdf("02_analysis/02_figures/gdp_number_of_articles_neg_bin.pdf")

ggplot(data = d, aes(x = (sd*(post_gdp)+mean), y = post_mean_lambda)) +
  geom_line(color = "palevioletred") +
  geom_rug(data = nr_articles_data, aes(x = gdp, y = nr_articles), sides = "b") +
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "palevioletred", alpha = 0.6) + 
  xlab("GDP per capita") + ylab("Number of Articles") +
  ylim(0, 100)+
  theme_minimal() +
  theme(text = element_text(size = 14, family = "serif")) 


dev.off()

range(nr_articles_data$nbi_stan)
mean <- mean(nr_articles_data$nbi)
sd <- sd(nr_articles_data$nbi)

post_nbi <- seq(-2.85, 2.85, length.out = 50)                 
post_lambda <- sapply(post_nbi, function(i) (1/(1+exp(-(post$intercept + post$slope_gdp*mean(nr_articles_data$gdp_stan) + post$slope_nbi*i)))))
post_mean_lambda <- apply(post_lambda*479, 2, mean)
post_CI_lambda <- apply(post_lambda*479, 2, quantile, probs = c(0.05, 0.950))




d <- data.frame(post_nbi = post_nbi,
                post_mean_lambda = post_mean_lambda,
                post_mean_CI_low = post_CI_lambda[1, ],
                post_mean_CI_high = post_CI_lambda[2,])

pdf("02_analysis/02_figures/nbi_number_of_articles_neg_bin.pdf")

ggplot(data = d, aes(x = (sd*(post_nbi)+mean), y = post_mean_lambda)) +
  geom_line(color = "palevioletred") +
  geom_rug(data = nr_articles_data, aes(x = nbi, y = nr_articles), sides = "b") +
  ylim(c(0, 30))+
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "palevioletred", alpha = 0.6) + 
  xlab("Biodiversity score") + ylab("Number of Articles") +
  theme_minimal() +
  theme(text = element_text(size = 14, family = "serif"))


dev.off()






