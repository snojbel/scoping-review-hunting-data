## ---------------------------
##
## Script name: length_of_data_set
##
## Purpose of script: To investigate the association between GDP, biodiversity and
##   publication year and the length of the datasets used in an article.
##
## Notes:
##   One row per article (articles.csv): the mean of the article's dataset lengths
##   (0, less than 6 months of data, is set to 0.5), and GDP and biodiversity
##   averaged over the article's territories. Each article gets the mean of its
##   territories' random effects (territories from article_territory.csv).
##
##   GDP is matched to the publication year. The GDP series starts in 1990, so
##   articles published before 1990 get the 1990 value (19 articles here);
##   earlier versions left them out.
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


# Load Data ---------------------------


fig_dir <- "02_analysis/03_figures/length_of_dataset"
dir.create(fig_dir, showWarnings = FALSE)

article_data <- read.csv("01_data/02_clean/03_article_data/articles.csv")
territory_data <- read.csv("01_data/02_clean/03_article_data/article_territory.csv")

gdp_article_data <- article_data |> 
  filter(!is.na(data_length), !is.na(avg_gdp), !is.na(avg_bio)) |> 
  mutate(mean_length = map_dbl(str_split(data_length, ", "), \(x) mean(as.numeric(x))),
         mean_length = ifelse(mean_length == 0, 0.5, mean_length),
         gdp_stan = (avg_gdp - mean(avg_gdp))/sd(avg_gdp),
         nbi_stan = (avg_bio - mean(avg_bio))/sd(avg_bio))

nrow(gdp_article_data)

country_vector <- c()
country_vector_indexer <- data.frame(article = rep(0, times = nrow(gdp_article_data)),
                                     start = 0, 
                                     end = 0)

territory_data <- territory_data |> 
  filter(article_id %in% gdp_article_data$article_id)
country_list <- sort(unique(territory_data$territory))
length(country_list)

start <- 1
for(i in 1:nrow(gdp_article_data)){
  countries <- match(territory_data$territory[territory_data$article_id == gdp_article_data$article_id[i]], country_list)
  country_vector <- c(country_vector, countries)
  country_vector_indexer$article[i] <- gdp_article_data$article[i]
  country_vector_indexer$start[i] <- start
  country_vector_indexer$end[i] <- start+(length(countries)-1)
  start <- start+length(countries)
  
}

# Plotting prior -------------------------------------

prior_mean <-  0
prior_sd <-  3
prior_sd_sd <-  1

intercept <- rnorm(1000, prior_mean, prior_sd)
slope_1 <- rnorm(1000, prior_mean, prior_sd)
slope_2 <- rnorm(1000, prior_mean, prior_sd)
slope_3 <- rnorm(1000, prior_mean, prior_sd)

indep_var <- (seq(-3, 3, length.out = 40))

prior_art = sapply(1:1000, function(i) exp(intercept[i] + slope_1[i]*indep_var + slope_2[i]*indep_var + slope_3[i]*indep_var))

color <- rgb(1, 0.5, 0.5, alpha = 0.1)

plot(NULL, xlim = c(-3, 3), ylim = c(0, 300))
for(i in 1:1000) lines(x = seq(from = -3, to = 3, length.out = 40), y = prior_art[,i], col = color)

d.prior <- data.frame(slope = rnorm(8000, prior_mean, prior_sd))





# Run model --------------------------------------------------------------------

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/05_length_of_dataset.stan")

stan_data <- list(N_a = nrow(gdp_article_data),
                  N_c = length(country_list),
                  N_cl = length(country_vector),
                  length_data = log(gdp_article_data$mean_length),
                  GDP = gdp_article_data$gdp_stan,
                  NBI = gdp_article_data$nbi_stan,
                  year = gdp_article_data$year-min(gdp_article_data$year)+1,
                  country_associations = country_vector,
                  country_start = country_vector_indexer$start,
                  country_end = country_vector_indexer$end,
                  prior_mean = 0,
                  prior_sd = 3,
                  prior_sd_int = 3,
                  prior_sd_sd = 1)


fit <- m$sample(
  data = stan_data,
  iter_warmup = 2000,
  iter_sampling = 2000,
  chains = 4,
  parallel_chains = 4,
  adapt_delta = 0.99)

post <- fit$draws(format = "df")

# Visual diagnostics, R-hat and Pareto-K-----------------------------------------------

# Chains and estimates
mcmc_areas(post, pars = c("intercept", "slope_gdp", "slope_nbi","slope_year", "sigma", "country_sd"))
mcmc_trace(post, pars = c("intercept", "slope_gdp", "slope_nbi","slope_year", "sigma", "country_sd"))

# R-hat and effective sample size (ESS)
fit$summary(variables = c("intercept", "slope_gdp", "slope_nbi", "slope_year", "sigma", "country_sd"))[c(1, 8:10)]
max(fit$summary()$rhat)

min(fit$summary()$ess_bulk, na.rm = T)
min(fit$summary()$ess_tail, na.rm = T)


# Pareto-K
loo_gdp <- loo(fit$draws(format = "array", variables = "log_lik"))
loo_gdp

max(loo_gdp$diagnostics$pareto_k)
# Results ----------------------------------------------------------------------

# Means:
fit$summary(variables = c("slope_gdp", "slope_nbi","slope_year", "country_sd"))[,1:2]
exp(fit$summary(variables = c("slope_gdp", "slope_nbi","slope_year", "country_sd"))[,2])
# 90% credible intervals:
fit$summary(variables = c("slope_gdp", "slope_nbi", "slope_year", "country_sd"),
            quantiles = ~ quantile(., probs = c(0.05, 0.95)))


# Collinearity -----------------------------------------------------------------

# Variance inflation factors (VIF) from the data and from the posterior draws of the slopes
data_x <- data.frame(gdp = gdp_article_data$gdp_stan, 
                     nbi = gdp_article_data$nbi_stan, 
                     year = gdp_article_data$year)
cor(data_x)
diag(solve(cor(data_x)))

post_slopes <- fit$draws(format = "matrix", variables = c("slope_gdp", "slope_nbi", "slope_year"))
cor(post_slopes)
diag(solve(cor(post_slopes)))




# Compare prior to posterior ---------------------------------------------------


pdf(file.path(fig_dir, "prior_posterior_gdp_length_of_data.pdf"))

ggplot(data = d.prior, aes(x = slope, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_gdp), color = "palevioletred") +
  xlab(expression(beta[1])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

pdf(file.path(fig_dir, "prior_posterior_nbi_length_of_data.pdf"))

ggplot(data = d.prior, aes(x = slope, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_nbi), color = "palevioletred") +
  xlab(expression(beta[2])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()


pdf(file.path(fig_dir, "prior_posterior_year_length_of_data.pdf"))

ggplot(data = d.prior, aes(x = slope, color = "black")) +
  geom_density(linetype = "dashed", color = "grey")+
  geom_density(data = post, aes(x = slope_year), color = "palevioletred") +
  xlab(expression(beta[3])) + ylab("Density") +
  scale_color_discrete(name = "Type", label = c("Prior", "Posterior"))+
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()


# Posterior predictive p-values (PPP) of mean and standard deviation -----------

mean(post$mean_gt)
mean(post$sd_gt)

summary_data <- data.frame(mean = post$mean_p,
                           sd = post$sd_p)
label <- data.frame(NULL)

pdf(file.path(fig_dir, "p_mean_length_of_data.pdf"))

ggplot(data = summary_data, aes(x= mean)) +
  geom_histogram(color="black", fill="grey", alpha = 0.8, bins = 50) +
  geom_text(data = label,  aes(x = 18, y = 600, label = "Observed mean"), 
            color = "palevioletred", family = "serif") +
  geom_vline(xintercept = mean(gdp_article_data$mean_length), 
             color = "palevioletred", linewidth = 0.8, linetype = "dashed") +
  xlab("Replicated mean") + ylab("Frequency") +
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

pdf(file.path(fig_dir, "p_sd_length_of_data.pdf"))

ggplot(data = summary_data, aes(x= sd)) +
  geom_histogram(color="black", fill="grey", alpha = 0.8, bins = 40) +
  geom_text(data = label,  aes(x = 50, y = 1800, label = "Observed sd"), 
            color = "palevioletred", family = "serif") +
  geom_vline(xintercept = sd(gdp_article_data$mean_length), 
             color = "palevioletred", linewidth = 0.8, linetype = "dashed") +
  xlab("Replicated sd") + ylab("Frequency") +
  theme_minimal() +
  theme(text = element_text(size = 13, family = "serif"))

dev.off()

# Probability integral transform (PIT) check -----------------------------------

post_length_pred <- fit$draws(format = "df", variables = "length_pred")[1:nrow(gdp_article_data)]
post_mean_length_pred <- apply(post_length_pred, 2, mean)
post_CI_length_pred <- apply(post_length_pred, 2, quantile, probs = c(0.05, 0.95))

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


p_values <- sapply(1:nrow(gdp_article_data), 
                   function(i){
                     mean(post_length_pred[,i] < gdp_article_data$mean_length[i])
                   })

mean(p_values)

p_data <- data.frame(p_values = p_values)

pdf(file.path(fig_dir, "p_pointwise_length_of_data.pdf"))

ggplot(data = p_data, aes(x= p_values)) +
  geom_histogram(color="black", fill="grey", breaks = seq(0,1,by=0.1)) +
  geom_hline(yintercept = nrow(p_data)/10,  linetype = "dashed", color = "palevioletred") +
  xlab("Randomised PIT p-values") + ylab("Frequency") +
  theme_minimal()

dev.off()

# Prior sensitivity checks ------------------------------------------------------

prior_sd <- c(3, 1, 5, 10)
prior_sd_sd <- c(1, 1, 1/2, 1/3)

prior_names <- c("Norm(0, 3)", "Norm(0, 1)", "Norm(0, 5)", "Norm(0, 10)")

post_values <- data.frame(prior = rep(prior_names, each = 8000),
                          slope_gdp = 0,
                          slope_nbi = 0,
                          slope_year = 0)

m <- cmdstan_model(stan_file = "02_analysis/01_scripts/02_stan_models/05_length_of_dataset.stan")

start <- 1

for(i in 1:length(prior_sd)){
  stan_data <- list(N_a = nrow(gdp_article_data),
                    N_c = length(country_list),
                    N_cl = length(country_vector),
                    length_data = log(gdp_article_data$mean_length),
                    GDP = gdp_article_data$gdp_stan,
                    NBI = gdp_article_data$nbi_stan,
                    year = gdp_article_data$year-min(gdp_article_data$year)+1,
                    country_associations = country_vector,
                    country_start = country_vector_indexer$start,
                    country_end = country_vector_indexer$end,
                    prior_mean = 0,
                    prior_sd = prior_sd[i],
                    prior_sd_int = prior_sd[i],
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
  post_values$slope_year[start:(start+7999)] <- unlist(fit$draws(format = "df", variables = "slope_year")[1])
  
  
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

year_mean <- post_values |> 
  filter(prior == "Norm(0, 3)") |> 
  summarise(mean = mean(slope_year)) |> 
  as.numeric()

pdf(file.path(fig_dir, "prior_sensitivity_gdp_length.pdf"))

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_gdp, fill = prior)) +
  geom_vline(xintercept = gdp_mean, linetype = "dashed") + 
  xlab(expression(beta[1])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()


pdf(file.path(fig_dir, "prior_sensitivity_nbi_length.pdf"))

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_nbi, fill = prior)) +
  geom_vline(xintercept = nbi_mean, linetype = "dashed") + 
  xlab(expression(beta[2])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()

pdf(file.path(fig_dir, "prior_sensitivity_year_length.pdf"))

ggplot(data = post_values) +
  geom_density(alpha = 0.3, aes(x = slope_year, fill = prior)) +
  geom_vline(xintercept = year_mean, linetype = "dashed") + 
  xlab(expression(beta[3])) + ylab("Density") +
  guides(fill=guide_legend(title=" ")) +
  theme_minimal() +
  theme(legend.position = "bottom",
        text = element_text(size = 13, family = "serif"))

dev.off()




# Plotting results -------------------------------------------------------------



range(gdp_article_data$gdp_stan)                             # To determine range to predict on
post_gdp <- seq(min(gdp_article_data$gdp_stan), max(gdp_article_data$gdp_stan), length.out = 50)
country_offset_mean <- mean(unlist(as.data.frame(post)[grep("^r_country", names(post))]))
post_mu <- sapply(post_gdp, function(i) exp(post$intercept + 
                                              post$slope_gdp*i + 
                                              post$slope_nbi*mean(gdp_article_data$nbi_stan) + 
                                              post$slope_year*mean(gdp_article_data$year-min(gdp_article_data$year)+1) +
                                              country_offset_mean))
post_mean_mu <- apply(post_mu, 2, mean)
post_CI_mu <- apply(post_mu, 2, quantile, probs = c(0.05, 0.95))

post_length_data <-  fit$draws(format = "df", variables = c("length_pred"))[c(1:nrow(gdp_article_data))]
post_mean_length_data <- apply(post_length_data, 2, mean)
post_CI_length_data <- apply(post_length_data, 2, quantile, probs = c(0.05, 0.95))


d <- data.frame(post_gdp = post_gdp,
                post_mean_mu = post_mean_mu,
                post_mean_CI_low = post_CI_mu[1, ],
                post_mean_CI_high = post_CI_mu[2,])

mean <- mean(gdp_article_data$avg_gdp)
sd <- sd(gdp_article_data$avg_gdp)


pdf(file.path(fig_dir, "length_of_data_set_gdp.pdf"))

ggplot(data = d, aes(x = sd*post_gdp+mean, y = post_mean_mu))+
  geom_line(color = "palevioletred") +
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "palevioletred", alpha = 0.6) + 
  geom_rug(data = gdp_article_data, aes(x = avg_gdp), inherit.aes = FALSE, sides = "b") +
  ylim(c(0, 20)) +
  xlab("GDP per capita") + ylab("Dataset temporal extent (Years)") +
  theme_minimal() +
  theme(text = element_text(size = 14, family = "serif"))


dev.off()

# Poster figure:

p <- ggplot(data = d, aes(x = sd*post_gdp+mean, y = post_mean_mu))+
  geom_line(color = "#252F2E") +
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "#92D09A", alpha = 0.6) +
  ylim(c(0, 20)) +
  xlab("GDP per capita") + ylab("Dataset temporal extent (Years)") +
  theme_minimal() +
  theme(text = element_text(size = 28, family = "serif"),
        panel.background = element_rect(fill='transparent'), #transparent panel bg
        plot.background = element_rect(fill='transparent', color=NA))

p

ggsave("99_misc/length_of_data_set_gdp.png", plot = p,
       width = 25, height = 25, units = "cm", dpi = 300)



range(gdp_article_data$nbi_stan)
post_nbi <- seq(min(gdp_article_data$nbi_stan), max(gdp_article_data$nbi_stan), length.out = 50)
post_mu <- sapply(post_nbi, function(i) exp(post$intercept + 
                                              post$slope_gdp*mean(gdp_article_data$gdp_stan) + 
                                              post$slope_nbi*i + 
                                              post$slope_year*mean(gdp_article_data$year-min(gdp_article_data$year)+1) +
                                              country_offset_mean))
post_mean_mu <- apply(post_mu, 2, mean)
post_CI_mu <- apply(post_mu, 2, quantile, probs = c(0.05, 0.95))

mean <- mean(gdp_article_data$avg_bio)
sd <- sd(gdp_article_data$avg_bio)
d <- data.frame(post_nbi = post_nbi,
                post_mean_mu = post_mean_mu,
                post_mean_CI_low = post_CI_mu[1, ],
                post_mean_CI_high = post_CI_mu[2,])

pdf(file.path(fig_dir, "length_of_data_set_nbi.pdf"))

ggplot(data = d, aes(x = sd*post_nbi+mean, y = post_mean_mu))+
  geom_line(color = "palevioletred") +
  geom_ribbon(aes(ymin= post_mean_CI_low, ymax = post_mean_CI_high),
              fill = "palevioletred", alpha = 0.6) + 
  geom_rug(data = gdp_article_data, aes(x = avg_bio), inherit.aes = FALSE, sides = "b") +
  ylim(c(0, 30)) +
  xlab("Biodiversity Score") + ylab("Dataset temporal extent (Years)") +
  theme_minimal() +
  theme(text =element_text(size = 14, family = "serif"))


dev.off()

