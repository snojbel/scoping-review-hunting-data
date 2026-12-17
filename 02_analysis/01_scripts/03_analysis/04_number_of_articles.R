## ---------------------------
##
## Script name: number_of_articles.R
##
## Purpose of script: To investigate a correlation between GDP, biodiversity
## and number of articles on hunting bag published in a territory.
##
## Authors: Izabel Eriksson Reuterborg, Doortje Theunissen
##
## Notes:
##   The number of wildlife papers per territory (Scopus, 04_wildlife_papers_scopus.R)
##   is the offset, so the slopes describe hunting-data articles per wildlife paper.
##   The call with states/provinces is used where it exists (13 countries).
##   Turkey, Georgia, Guinea and Niger are left out: their names also match other
##   things (wild turkey, the US state, guinea fowl and the other Guineas, the
##   Niger River and Delta), so their wildlife counts are inflated. Wildlife
##   papers compared with neighbours (Scopus, 2026-10-21):
##     Turkey   12,751   Iran 2,174 (similar population), Greece 1,277
##     Guinea    4,262   Sierra Leone 100, Liberia 83
##     Georgia   1,913   Armenia 127, Azerbaijan 175
##     Niger     1,071   Mali 135, Chad 139, Burkina Faso 132
##   Guinea's 2 articles drop out of this model; the other three have none. The
##   sensitivity check before "Plotting results" refits the model with all four.
##
##   The articles are a random subsample of about half of the eligible literature.
##   This scales the expected count in every territory by the same fraction, which
##   the intercept absorbs; the GDP and biodiversity effects are not affected.
##   Predicted numbers of articles refer to the subsample.
##
## ---------------------------

options(scipen = 6, digits = 4) # non-scientific notation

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

fig_dir <- "02_analysis/03_figures/number_of_articles"
dir.create(fig_dir, showWarnings = FALSE)

nr_articles_data <- read.csv("01_data/02_clean/03_article_data/territories.csv") |>
  filter(!is.na(gdp_2024), !is.na(nbi),
         !territory %in% c("Turkey", "Georgia", "Guinea", "Niger")) |>
  mutate(n_wildlife = coalesce(n_wildlife_subnational, n_wildlife_country),
         gdp = gdp_2024,
         gdp_stan = (gdp - mean(gdp))/sd(gdp),
         nbi_stan = (nbi - mean(nbi))/sd(nbi))

nrow(nr_articles_data)
sum(nr_articles_data$nr_articles > 0)


# Prior Check --------------------------------------------------------------------

t <- 100

intercept <- (rnorm(t, mean = 0, sd = 3))
slope_1 <- (rnorm(t, mean = 0, sd = 3))
slope_2 <- (rnorm(t, mean = 0, sd = 3))
slope_3 <- (rnorm(t, mean = 0, sd = 3))
dependent_value <- seq(-2,2,length.out=50)

prior <- sapply(1:t, function(i) 1/(1+(exp(-((intercept[i] + slope_1[i]*dependent_value + slope_2[i]*rep(1, times =50) + slope_3[i]*rep(1, times =50)))))))
color <- rainbow(100, alpha = 0.2)

plot(NULL, xlim = c(-2,2), ylim = c(0, 1))
for(i in 1:t) lines(x = dependent_value, y = prior[,i], col = color[i])


prior_mean <-  0
prior_sd <-  3


slope_gdp_p <- rnorm(8000, prior_mean, prior_sd)

d.prior <- data.frame(slope_gdp_p = slope_gdp_p)

# Prior for phi

phi <- 10
mu <- 0.01

par(mfrow=c(3,2))

for(p in c(1, 10, 30, 100, 500, 1000)){
  
  alpha <- mu*p
  beta <- p*(1-mu)
  
  beta <- rbeta(n=10000, shape1=alpha, shape2=beta)
  
  
  Nr_articles <- rbinom(n = 10000, size = 1000, prob = beta)
  
  
  hist(Nr_articles, xlim = c(0, 400), breaks = 1000)
  abline(v = mu*1000, col = "red")
  
}

prior_sd_sd <-  0.01

# Binomial ----------------------------------------------------------------------

stan_data <- list(N_a = nrow(nr_articles_data),
                  Nr_articles = nr_articles_data$nr_articles,
                  N_wildlife = nr_articles_data$n_wildlife,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 3,
                  prior_sd_i = 3,
                  prior_sd_sd = 0.01)



m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_number_of_articles_binomial.stan")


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
                  Nr_articles = nr_articles_data$nr_articles,
                  N_wildlife = nr_articles_data$n_wildlife,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 3,
                  prior_sd_i = 3,
                  prior_sd_sd = 0.01)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_number_of_articles_betabinomial.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)

# Visual diagnostics, R-hat and Pareto-K-----------------------------------------------

# Chains and estimates 
post <- fit$draws(format = "df")
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi"))

# R-hat and effective sample size (ESS)
fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi"))[c(1, 8:10)]
max(fit$summary()$rhat)

min(fit$summary()$ess_bulk, na.rm = T)
min(fit$summary()$ess_tail, na.rm = T)


# Pareto K
log_lik <- fit$draws(format = "array", variables = "log_lik")
loo_betabinom <- loo(log_lik)
loo_betabinom

max(loo_betabinom$diagnostics$pareto_k)
# Pareto Smoothed Importance Sampling Leave-One-Out Cross-Validation of beta binomial and negative binomial ------

loo_compare(loo_binom, loo_betabinom)


# Results ----------------------------------------------------------------------

# Means:
means <- fit$summary(variables = c("slope_gdp", "slope_nbi"))[,1:2]
odds_ratio <- 1/(1+exp(-means[2]))/(1-(1/(1+exp(-means[2]))))

# 90% credible intervals:
cred <- fit$summary(variables = c("slope_gdp", "slope_nbi"),
                    quantiles = ~ quantile(., probs = c(0.05, 0.95)))
odds_ratio_cred <- 1/(1+exp(-cred[2:3]))/(1-(1/(1+exp(-cred[2:3]))))



# Collinearity -----------------------------------------------------------------

# Variance inflation factors (VIF) from the data and from the posterior draws of the slopes
data_x <- nr_articles_data[, c("gdp_stan", "nbi_stan")]
cor(data_x)
diag(solve(cor(data_x)))

post_slopes <- fit$draws(format = "matrix", variables = c("slope_gdp", "slope_nbi"))
cor(post_slopes)
diag(solve(cor(post_slopes)))


# Compare prior to posterior ---------------------------------------------------


pdf(file.path(fig_dir, "prior_posterior_b1_number_of_articles.pdf"))

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_gdp), color = "palevioletred") +
  xlab(expression(beta[1])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

pdf(file.path(fig_dir, "prior_posterior_b2_number_of_articles.pdf"))

ggplot(data = d.prior, aes(x = slope_gdp_p, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_nbi), color = "palevioletred") +
  xlab(expression(beta[2])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

# Posterior predictive p-values (PPP) of mean, standard deviation and share of zeros -----------

mean(post$mean_gt)
mean(post$sd_gt)
mean(post$zero_gt)

summary_data <- data.frame(mean = post$mean_p,
                           sd = post$sd_p,
                           zero = post$zero_p)
label <- data.frame(NULL)

pdf(file.path(fig_dir, "p_mean_number_of_articles.pdf"))

ggplot(data = summary_data, aes(x= mean)) +
  geom_histogram(color="black", fill="grey", alpha = 0.8, bins = 30) +
  geom_text(data = label,  aes(x = 30, y = 3000, label = "Observed mean"),
            color = "palevioletred", family = "serif") +
  geom_vline(xintercept = mean(nr_articles_data$nr_articles),
             color = "palevioletred", linewidth = 0.8, linetype = "dashed") +
  xlab("Replicated mean") + ylab("Frequency") +
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

pdf(file.path(fig_dir, "p_sd_number_of_articles.pdf"))

ggplot(data = summary_data, aes(x= sd)) +
  geom_density() +
  geom_histogram(color="black", fill="grey", alpha = 0.8, bins = 30) +
  geom_text(data = label,  aes(x = 250, y = 3700, label = "Observed sd"),
            color = "palevioletred", family = "serif") +
  geom_vline(xintercept = sd(nr_articles_data$nr_articles), color = "palevioletred",
             linewidth = 0.8, linetype = "dashed") +
  xlab("Replicated sd") + ylab("Frequency") +
  theme_minimal() +
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

pdf(file.path(fig_dir, "p_zero_number_of_articles.pdf"))

ggplot(data = summary_data, aes(x= zero)) +
  geom_histogram(color="black", fill="grey", alpha = 0.8, bins = 30) +
  geom_vline(xintercept = mean(nr_articles_data$nr_articles == 0), color = "palevioletred",
             linewidth = 0.8, linetype = "dashed") +
  xlab("Replicated share of territories without articles") + ylab("Frequency") +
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

prior_sd <- c(3, 1, 10, 100)
prior_sd_sd <- c(0.01, 0.01, 0.01, 0.01)

prior_names <- c("Norm(0, 3)", "Norm(0, 1)", "Norm(0, 10)", "Norm(0, 100)")

post_values <- data.frame(prior = rep(prior_names, each = 8000),
                          slope_gdp = 0,
                          slope_nbi = 0)


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_number_of_articles_betabinomial.stan")

start <- 1

for(i in 1:length(prior_sd)){
  stan_data <- list(N_a = nrow(nr_articles_data),
                    Nr_articles = nr_articles_data$nr_articles,
                    N_wildlife = nr_articles_data$n_wildlife,
                    GDP = nr_articles_data$gdp_stan,
                    NBI = nr_articles_data$nbi_stan,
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
  filter(prior == "Norm(0, 3)") |>
  summarise(mean = mean(slope_gdp)) |>
  as.numeric()

nbi_mean <- post_values |>
  filter(prior == "Norm(0, 3)") |>
  summarise(mean = mean(slope_nbi)) |>
  as.numeric()

pdf(file.path(fig_dir, "prior_sensitivity_gdp_number_of_articles.pdf"))

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_gdp, fill = prior)) +
  geom_vline(xintercept = gdp_mean, linetype = "dashed") +
  xlab(expression(beta[1])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()

pdf(file.path(fig_dir, "prior_sensitivity_nbi_number_of_articles.pdf"))

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_nbi, fill = prior)) +
  geom_vline(xintercept = nbi_mean, linetype = "dashed") +
  xlab(expression(beta[2])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()

# Sensitivity to exp

prior_sd <- c(3, 3, 3, 3)
prior_sd_sd <- c(0.01, 0.1, 0.001, 1)

prior_names <- c("Exp(0.01)", "Exp(0.1)", "Exp(0.001)", "Exp(1)")

post_values <- data.frame(prior = rep(prior_names, each = 8000),
                          slope_gdp = 0,
                          slope_nbi = 0)


m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_number_of_articles_betabinomial.stan")

start <- 1

for(i in 1:length(prior_sd)){
  stan_data <- list(N_a = nrow(nr_articles_data),
                    Nr_articles = nr_articles_data$nr_articles,
                    N_wildlife = nr_articles_data$n_wildlife,
                    GDP = nr_articles_data$gdp_stan,
                    NBI = nr_articles_data$nbi_stan,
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
  filter(prior == "Exp(0.01)") |>
  summarise(mean = mean(slope_gdp)) |>
  as.numeric()

nbi_mean <- post_values |>
  filter(prior == "Exp(0.01)") |>
  summarise(mean = mean(slope_nbi)) |>
  as.numeric()

pdf(file.path(fig_dir, "prior_sensitivity_sd_gdp_number_of_articles.pdf"))

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_gdp, fill = prior)) +
  geom_vline(xintercept = gdp_mean, linetype = "dashed") +
  xlab(expression(beta[1])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()

pdf(file.path(fig_dir, "prior_sensitivity_sd_nbi_number_of_articles.pdf"))

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_nbi, fill = prior)) +
  geom_vline(xintercept = nbi_mean, linetype = "dashed") +
  xlab(expression(beta[2])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()


# Sensitivity check: including Turkey, Georgia, Guinea and Niger ----------------

nr_articles_all <- read.csv("01_data/02_clean/03_article_data/territories.csv") |>
  filter(!is.na(gdp_2024), !is.na(nbi)) |>
  mutate(n_wildlife = coalesce(n_wildlife_subnational, n_wildlife_country),
         gdp_stan = (gdp_2024 - mean(gdp_2024))/sd(gdp_2024),
         nbi_stan = (nbi - mean(nbi))/sd(nbi))

stan_data <- list(N_a = nrow(nr_articles_all),
                  Nr_articles = nr_articles_all$nr_articles,
                  N_wildlife = nr_articles_all$n_wildlife,
                  GDP = nr_articles_all$gdp_stan,
                  NBI = nr_articles_all$nbi_stan,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 1.5,
                  prior_sd_i = 1.5,
                  prior_sd_sd = 0.01)

fit_all <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)

fit_all$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta"))[c(1, 8:10)]

# Means:
means_all <- fit_all$summary(variables = c("slope_gdp", "slope_nbi"))[,1:2]
odds_ratio_all <- 1/(1+exp(-means_all[2]))/(1-(1/(1+exp(-means_all[2]))))

# 90% credible intervals:
cred_all <- fit_all$summary(variables = c("slope_gdp", "slope_nbi"),
                    quantiles = ~ quantile(., probs = c(0.05, 0.95)))
odds_ratio_cred_all <- 1/(1+exp(-cred_all[2:3]))/(1-(1/(1+exp(-cred_all[2:3]))))



# Sensitivity check: GDP year ---------------------------------------------------

# The main model uses GDP in 2024. Refit with GDP in 2005 and with the mean GDP
# over 1990-2024, on the territories that have all three (Djibouti has no 2005
# GDP, so 151 instead of 152). Each GDP variable is standardised on these
# territories, so the rate ratios are per SD of that variable.

gdp_vars <- c("gdp_2024", "gdp_2005", "gdp_mean_1990_2024")

nr_articles_gdp <- read.csv("01_data/02_clean/03_article_data/territories.csv") |>
  filter(!is.na(nbi), !territory %in% c("Turkey", "Georgia", "Guinea", "Niger"),
         if_all(all_of(gdp_vars), ~ !is.na(.x))) |>
  mutate(n_wildlife = coalesce(n_wildlife_subnational, n_wildlife_country),
         nbi_stan = (nbi - mean(nbi))/sd(nbi))

nrow(nr_articles_gdp)

# Correlation between the three GDP variables
cor(nr_articles_gdp[, gdp_vars])

gdp_year_results <- data.frame(NULL)

for(v in gdp_vars){
  gdp <- nr_articles_gdp[[v]]
  
  stan_data <- list(N_a = nrow(nr_articles_gdp),
                    Nr_articles = nr_articles_gdp$nr_articles,
                    N_wildlife = nr_articles_gdp$n_wildlife,
                    GDP = (gdp - mean(gdp))/sd(gdp),
                    NBI = nr_articles_gdp$nbi_stan,
                    prior_mean_s = 0,
                    prior_mean_i = 0,
                    prior_sd_s = 1.5,
                    prior_sd_i = 1.5,
                    prior_sd_sd = 0.01)
  
  fit_gdp <- m$sample(
    data = stan_data,
    iter_warmup = 2000,
    iter_sampling = 2000,
    chains = 4,
    parallel_chains = 4)
  
  # R-hat and effective sample size (ESS)
  print(fit_gdp$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "beta"))[c(1, 8:10)])
  
  gdp_year_results <- rbind(gdp_year_results,
                            cbind(gdp = v,
                                  gdp_sd = sd(gdp),
                                  variable = c("slope_gdp", "slope_nbi"),
                                  (fit_gdp$summary(variables = c("slope_gdp", "slope_nbi"),
                                                      mean, ~ quantile(., probs = c(0.05, 0.95)))[2:4])))
}

# Rate ratios per SD of each GDP variable
gdp_year_results






# Plotting results -------------------------------------------------------------


stan_data <- list(N_a = nrow(nr_articles_data),
                  Nr_articles = nr_articles_data$nr_articles,
                  N_wildlife = nr_articles_data$n_wildlife,
                  GDP = nr_articles_data$gdp_stan,
                  NBI = nr_articles_data$nbi_stan,
                  prior_mean_s = 0,
                  prior_mean_i = 0,
                  prior_sd_s = 1.5,
                  prior_sd_i = 1.5,
                  prior_sd_sd = 0.01)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/04_number_of_articles_betabinomial.stan")


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4)


post <- fit$draws(format = "df")

# Expected number of articles per 1,000 wildlife papers
range(nr_articles_data$gdp_stan)                    # To determine range for which we want to predict over
post_gdp <- seq(min(nr_articles_data$gdp_stan), max(nr_articles_data$gdp_stan), length.out = 50)
post_lambda <- sapply(post_gdp, function(i) 1/(1+exp(-(post$intercept + post$slope_gdp*i + post$slope_nbi*mean(nr_articles_data$nbi_stan)))))
post_mean_lambda <- apply(post_lambda*1000, 2, mean)
post_CI_lambda <- apply(post_lambda*1000, 2, quantile, probs = c(0.05, 0.950))


mean <- mean(nr_articles_data$gdp)
sd <- sd(nr_articles_data$gdp)
range(nr_articles_data$gdp)
d <- data.frame(post_gdp = post_gdp,
                post_mean_lambda = post_mean_lambda,
                post_mean_CI_low = post_CI_lambda[1, ],
                post_mean_CI_high = post_CI_lambda[2,])

pdf(file.path(fig_dir, "gdp_number_of_articles_beta_bin.pdf"))

ggplot(data = d, aes(x = (sd*(post_gdp)+mean), y = post_mean_lambda)) +
  geom_line(color = "palevioletred") +
  geom_rug(data = nr_articles_data, aes(x = gdp), inherit.aes = FALSE, sides = "b") +
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "palevioletred", alpha = 0.6) +
  xlab("GDP per capita") + ylab("Articles per 1,000 wildlife papers") +
  theme_minimal() +
  theme(text = element_text(size = 14, family = "serif"))


dev.off()

# Poster figure

p <- ggplot(data = d, aes(x = (sd*(post_gdp)+mean), y = post_mean_lambda)) +
  geom_line(color = "#252F2E") +
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "#92D09A", alpha = 0.6) +
  xlab("GDP per capita") + ylab("Hunting articles per 1,000 wildlife articles") +
  theme_minimal() +
  theme(text = element_text(size = 28, family = "serif"),
        panel.background = element_rect(fill='transparent'), #transparent panel bg
        plot.background = element_rect(fill='transparent', color=NA),)

p

ggsave("99_misc/gdp_number_of_articles_beta_bin.png", plot = p,
       width = 25, height = 25, units = "cm", dpi = 300)

range(nr_articles_data$nbi_stan)
mean <- mean(nr_articles_data$nbi)
sd <- sd(nr_articles_data$nbi)

post_nbi <- seq(min(nr_articles_data$nbi_stan), max(nr_articles_data$nbi_stan), length.out = 50)
post_lambda <- sapply(post_nbi, function(i) 1/(1+exp(-(post$intercept + post$slope_gdp*mean(nr_articles_data$gdp_stan) + post$slope_nbi*i))))
post_mean_lambda <- apply(post_lambda*1000, 2, mean)
post_CI_lambda <- apply(post_lambda*1000, 2, quantile, probs = c(0.05, 0.950))




d <- data.frame(post_nbi = post_nbi,
                post_mean_lambda = post_mean_lambda,
                post_mean_CI_low = post_CI_lambda[1, ],
                post_mean_CI_high = post_CI_lambda[2,])

pdf(file.path(fig_dir, "nbi_number_of_articles_beta_bin.pdf"))

ggplot(data = d, aes(x = (sd*(post_nbi)+mean), y = post_mean_lambda)) +
  geom_line(color = "palevioletred") +
  geom_rug(data = nr_articles_data, aes(x = nbi), inherit.aes = FALSE, sides = "b") +
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "palevioletred", alpha = 0.6) +
  xlab("Biodiversity score") + ylab("Articles per 1,000 wildlife papers") +
  theme_minimal() +
  theme(text = element_text(size = 14, family = "serif"))


dev.off()
